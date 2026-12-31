# MEMO — gausscode: native correlated-Gaussian solver for A=2..6

`gausscode` is a C++17 library and CLI for the intrinsic
correlated-Gaussian Rayleigh–Ritz problem: the deuteron (²H), ³H, ⁴He,
trapped neutron–alpha (A=5, S and P) and trapped A=6 \(L^\pi=0^+\) levels
in the spatial \([42]\) sector. Energies are in MeV and distances in fm;
the Hamiltonian uses equal nucleon masses and two-body nuclear forces.
The frozen Python reference implementation lives in `legacy/`; its memo
is `../legacy/docs/solver.md`. The retired legacy C++/extended backend is
archived under `../legacy/cpp/` and is not built. Code comments and the
theory note (`CG_FewBody.tex`) are canonical for interfaces and formulas;
this memo maps the modules.

## 1. Ground rules

- \(K=\hbar^2/m_N=41.4674518\) MeV fm² (`PhysConst.K`). Physical
  constants live in `PhysConst` (`cpp/inc/gausscode/PhysConst.h`,
  `cpp/src/PhysConst.cpp`) with the fdv2 baseline: `hbarC` 197.3269804
  MeV fm, `mN` 939.0 MeV, `mpi` 138.03 MeV, `gA` 1.29, `fpi` 92.4 MeV;
  `massP` 938.27208943 MeV and the proton/neutron charge radii are
  gausscode-only inputs of the one-body charge radius. Constants are
  passed explicitly (no global set), can be overridden by job keys
  (`hbarC`, `mN`/`massN`, `mpi`/`massPi`, `gA`, `fpi`, `massP`,
  `r_proton`, `r2_neutron`) and are recorded in the run record and
  fixture manifest.
- `Geometry(A)` returns \(J^T\) and pair directions \(n_{ij}\):
  \(X=Jr\) gives \(d=A-1\) orthonormal Jacobi rows in fm and
  \(\mathbf r_i-\mathbf r_j=\sqrt2 X^T n_{ij}\) (CG_FewBody [eq:H],
  [eq:pair-direction]).
- A width matrix \(B\) (fm⁻²) enters \(\exp[-\tr(X^TBX)/2]\); an SU(4)
  shape is `(B, v)` with the \(L=1\) direction \(v\) supplying \(v^TX_z\).
  The width scale \(h/K\) is a basis parameter, independent of the
  retained trap \(h_0\).
- Free-space calculations use `traps=(0,)`. Untrapped Ritz levels above
  a breakup threshold are discretized continuum states.
- The overlap tolerance (`--overlap-tolerance`, default 1e-8; `cutoff`
  is reserved for physics cutoffs) filters the normalized overlap
  eigenvalues after dropping diagonals below the floor; see
  `MetricMap.h` and [eq:canonical-transform], [eq:ritz].

## 2. Physics conventions

### Forces

| kind | pair operator | R (fm) | strength (MeV) |
|---|---|---:|---|
| `separable` | SU(4) normalized rank-one Gaussian projector | 1.77479439 | g = −16.95832788 |
| `local` | SU(4) multiplicative Gaussian | 2.06472 | V = −33.801424 |
| `spin-local` | \((V_c+V_\sigma\,\sigma_i\cdot\sigma_j)e^{-r^2/R^2}\) | 2.06472 | V_c = −38.814608, V_σ = −5.013184 |

- `--range`, `--strength` and `--spin-strength` override defaults;
  `Interaction` validates positive range, finite strengths and
  spin-strength only for the spin-local kind. A central Gaussian
  calibrated for the deuteron uses `--force local --range ... --strength
  ...`; there is no separate force kind.
- Both SU(4) forces work in all five solvers. Spin-local supports the
  \(L=0\) deuteron, triton and alpha; `n-alpha` and `a6` reject it. The
  packed forces are tuned for A=3,4 (deuteron values are not physical).
- Many-body Gaussian separable projector terms add to the SU(4) path:
  `ForceTerm` (body rank b = 2..4, `kappa = Lambda^2`, strength g)
  in `Interaction.h`; see [eq:multi-sep-force] and
  `Projector.h`/`MultiForce.h`.

### Spatial symmetry (SU(4) path)

- A=2,3,4: full symmetrizer, weights \(1/A!\); A=2 pairs the symmetric
  space with \((S,T)=(1,0)\) and \((0,1)\).
- A=5: core-symmetric line of [41], weights
  \((5\mathbf 1_{\pi(5)=5}-1)/120\); the \(L=1\) relative factor permits
  the P wave.
- A=6: [42] pair-incidence weights (1.5, −2.25, 9 over 720); shapes
  invariant under the valence exchange \(\tau=(5\,6)\) store one
  representative per ket-permutation pair with combined weight
  ([eq:valence-exchange]); see `Symmetry.h/.cpp`.

### Spin-local path

- A=3,4 with explicit spin and isospin: four internal components per
  width (pair-12 singlet/triplet couplings for spin and isospin)
  ([eq:internal-basis], [eq:antisymmetrizer]); dimensionless widths act
  on \(X/R\), kinetic and radius restore \(K/R^2\) and \(R^2\)
  ([eq:spin-units]). \(\sigma_i\cdot\sigma_j=2P_{ij}^{(\sigma)}-I\).
- `SpinLocal.h/.cpp`: `buildSpinMatrices`, closed-form
  `inverseDeterminant` (2×2/3×3), and the P4a momentum-space
  `momentumSpinLocalPotential` (1S0/3S1 S-S blocks with pair
  spin-isospin projectors).

### Momentum-space NN pair kernels (P4a)

`Momentum.h/.cpp` implements the generic energy-independent
partial-wave adapter (CG_FewBody [eq:momentum-contraction],
[eq:spectral-kernel], [eq:spectral-angular], [eq:nn2b-adapter]):

- `glTailGrid(n, nTail, lambda)`: Gauss-Legendre on [0, lambda] plus a
  tangent-mapped tail; `p` in fm⁻¹ and `w` integrates dp; contraction
  weights are `d_i = w_i p_i^2`.
- `pairSpectralKernel` derives
  \(K(p',p)=\mathcal N e^{-a p'^2-b p^2+c\mathbf p'\cdot\mathbf p}\)
  from the pair-frame blocks of \(QB^{-1}Q^T\); `normalized` selects
  normalized primitives (spin-local) over the SU(4) convention.
  `spectralKernelValue` evaluates the diagonal l projection with scaled
  modified spherical Bessel functions: \(4\pi i_l(c p'p)\).
- `NNTable` blocks: `1S0` (l=0), `3S1` (l=0,l=0), `SD` (bra l=0, ket
  l=2), `DS`, `D3D1` (l=2), plus `scalar:<l>`. Y-projected kernel in
  MeV fm³, p in fm⁻¹; the 2^(3/4) leg factor belongs to the primitives,
  and the producer's regulator is already included.
- Text format `gausscode-nn-table v1` (header `schema`, `preset`,
  `code_version`, `code_commit`, `producer`, resolved `regulator`,
  `gaussian_power`, `nz`, `lambda_reg`, `job` export specification,
  `parameters_sha256` resolved-parameter digest, `physconst`, `mesh`,
  always-present `channels`, `p`, `w`, `sha256` of the block body and
  `manifest_sha256` of all non-comment header lines except the two hash
  lines; `block <token>` sections). `readNNTable` validates the manifest
  and body hashes and requires the provenance fields; fdv2-produced
  tables additionally require positive cutoff/power/`nz`, a non-empty
  job/channels and `parameters_sha256`. `ExportNN`
  (`cpp/tools/ExportNN.cpp`) converts fdv2/nn2b tables:
  `p_fm = p_MeV/hbarC`, `w_fm = w_MeV/hbarC`,
  `V_Y = (hbar c)^3/m_N V_nn2b` (fdv2's LS-convention partial-wave
  kernels carry `m_N/(2 pi)^3` relative to the
  `<r|p> = e^{i p r}` plane-wave kernel; the R17–R27 conversion used
  `(2 pi)^3/m_N` and was corrected in R28).
- Solver wiring (R296b): core `Interaction` is table-free. The extended
  `TableForce` handle (`inc-extended/gausscode/extended/TableForce.h`,
  `src/TableForce.cpp`; content digest and path/file-digest cache loader)
  and table assembly helpers (`TableSolver.h/.cpp`) build primitive
  matrices passed to core solvers via `SolveExtras` (`extraPotentials`
  indexed by orbital L, plus `alphaGroundsOverride`). SU(4) L=0
  contracts 3S1 S-S (`su4TablePotential` -> `momentumPairOperator`),
  spin-local contracts 1S0 and 3S1 S-S (`spinLocalTablePotential` ->
  `momentumSpinLocalPotential`), cluster paths use
  `clusterTablePotential`/`clusterOrbitalTablePotential`, and
  table-aware alpha grounds use `tableAlphaGrounds`. D-wave blocks are
  imported/validated but need the P4b orbital space. `interpolateTable`
  provides bilinear values on the grid.

### Pair-level EFT operators (P5-1)

`EftOperators.h/.cpp` implements the pair-level P5 operators in the same
NNTable convention ([eq:gaussian-leg-regulator],
[eq:derivative-contacts], [eq:sd-separable], [eq:ope-momentum]):

- `EftRegulator {lambdaMev, power=2, hbarC}`: separable leg regulator
  `f(p) = exp(-(p/Lambda)^power)`, `Lambda = lambdaMev/hbarC` in fm⁻¹
  (power 2 is the standard Gaussian; power 4 matches fdv2 `gaussian4`).
- `eftContactTable`: 1S0 `C2s (p'^2+p^2)`, 3S1 `C2t (p'^2+p^2)`,
  3P0 `CP0 p' p` (CP0 in MeV fm^5), SD `-C2SD p^2`, DS `-C2SD p'^2` (Lyu signs;
  `C_SD^note = -C2SD`) times `f(p') f(p)`; blocks 1S0, 3S1, 3P0, SD, DS
  and zero D3D1, manifest `preset=analytic-contacts`, `lambda_reg`.
- `eftOpeTable`: static OPE in the Y-projected convention, `EftOpePart`
  `Both|Central|Tensor`, projected by direct angular quadrature
  (`angularOrder` GL nodes in cos(theta) and 3*order in the relative
  angle, trapezoid in the relative azimuth); blocks 1S0, 3S1, SD, DS,
  D3D1 (3S1–3D1 coupled at j=1). The singlet 1S0 (and the triplet
  central) block is the closed form
  `+|pref| 2 pi f f [2 - mu^2/(2 p' p) ln(...)]`.
- `NNTable` manifest keys `lambda_reg` (cutoff in MeV, 0 for no
  regulator), `gaussian_power`, `nz`, `job`, `parameters_sha256`,
  `code_version`, `code_commit` and `manifest_sha256`; written by both
  `ExportNN` and `writeNNTable` (neutral defaults for manufactured
  tables) and validated on read.
- `eftOpeChannelBlocks(grid, constants, regulator, channels, part,
  angularOrder)` (P4a-4, [eq:ope-partial-waves]): general static-OPE
  partial-wave projection for arbitrary `PairChannel{l,s,j,t}` (tensor
  partner l±2 attached automatically; 1 block uncoupled, 4 blocks
  coupled, smaller l first); blocks are `EftOpeChannelBlock{lp,l,s,j,t,
  values}`. Part split fixed in R30: `Central` is the full
  (q²/3)σ·σ part (diagonal in l; `d3d1` nonzero) and `Tensor = Both −
  Central` block by block (the R28 code left `central.d3d1` zero and
  subtracted the l=0 singlet from the tensor D3D1 block). `eftOpeTable`
  is now a wrapper for the 1S0 and 3S1–3D1 channels.
- Spin rank-2 pair tensors (P5-3a, [eq:pair-tensor]):
  `spinIsospinSpace(A, twoS, twoT, twoMS, twoMT)` builds the explicit
  spin-isospin basis at arbitrary magnetic labels (spin words outer, bit
  0 = +1/2); `SpinIsospinSpace::pairTensor`/`pairSpinTensor`/`pairScalar`
  give the five real solid-harmonic components `S^c` (Hermitian complex
  matrices), the symmetric Cartesian `T^{ab}` and `s_i.s_j`; the
  `applyPairTensor`/`applyPairSpinTensor`/`applyPairScalar` actions take
  word vectors; cross-sector `spinIsospinPairTensor(bra, ket, pair, c)`
  blocks follow the same convention for arbitrary M. Identities:
  sum_c S_c^2 = (25/(32 pi)) P^{s=1}, s_i.s_j = P^{s=1} - 3/4, S_c
  annihilates the pair singlet; per-pair strength 25/(64 pi) for the
  triton S'=3/2 and alpha S'=2 (zero other channels); the pair sum
  annihilates the SU(4) singlet. `buildExplicitSectorMatrices` has a
  (particles, basis, twoS, twoT, orbitalL, twoMS, twoMT) overload; the
  sector matrices are M-independent.
- `NNTable` schema (P4a-4): generic blocks `pw:<lp>,<l>,<s>,<j>,<t>`
  in `NNTable::pw` (`PWBlock`), optional `channels` manifest line,
  `NNTable::findBlock(lp,l,s,j,t)` (named S/P members first, `nullptr`
  when absent); reader and writer validate generic quantum numbers,
  triangles, pair antisymmetry parity, duplicates, adjoint Hermiticity
  across `SD`/`DS` and generic partners and symmetric diagonal blocks
  (including `scalar:<l>`); the writer also rejects negative orbital l.

### Explicit-sector momentum pair operators (P5-2)

`ExplicitMomentum.h/.cpp` gives the many-body L=0 matrix elements of
momentum-space pair operators in the explicit A=2..4 (S,T) sectors
([eq:sector-momentum], [eq:singlet-pair-weights]):

- `ExplicitPairTerm {block, l, s, t, strength}`: one pair-summed term
  `(2l+1) K^{(l)} V_block(p', p) P^s_k P^t_k`; l=0 for the S-wave blocks
  (`table.s1s0` with (0,1), `table.s3s1` with (1,0)); l>0 only for
  spin-independent central blocks (`scalar[l]` summed over the complete
  projector set).
- `momentumExplicitPairOperator(A, basis, space, table, terms)`:
  `(dim*shapes)^2` primitive matrix (row-major index `dim*shape +
  internal`, the `ExplicitSectorMatrices` layout), normalized-primitive
  convention `det(2B)^(3/4)` per side, MeV:
  `(1/A!) sum_q sum_k K^{(0)} * (P^s_k sgn(q) U_q)`, symmetric output;
  A=2,3,4; physical fm⁻² widths (not the X/R scaling).
- `explicitPairApply(...)`: `PrimitiveApply` adapter for `blockMatrix` /
  `applyBlock` with `explicitSectorMap`.
- On the SU(4)-singlet internal state the S-wave operator equals
  `half C[1S0] + half C[3S1]` (C = the SU(4) l=0 contraction); equal
  blocks recover the SU(4) result. 3P0 and the tensor/S-D blocks vanish
  in total L=0 by rank selection (the J-coupled L=2 tensor transition is
  in `ExplicitTensor`, below); the SU(4) path keeps the 3S1 block as the
  common-strength representative.

### Explicit-sector tensor transitions (P5-3b)

`ExplicitTensor.h/.cpp` gives the spin rank-2 / S-D many-body transition
from the total-L=0 scalar-Gaussian sectors to the total-L=2 quadratic
global-vector sectors ([eq:tensor-transition], [eq:tensor-source]):

- `ExplicitTensorTerm {block, lp, l, s, j, t, strength, table}`: one
  Y-projected pair partial-wave block `V^{sjt}_{lp,l}` (bra pair lp, ket
  pair l); arbitrary s=1 channels with `|lp-l|<=2` and the triangle/parity
  rules (3S1-3D1, P waves, 3D2/3D3/3D3-3G3, ...), including both isospin
  channels t=0,1; s=0 and scalar l=lp=0 terms vanish. `table` names the
  grid source of the block and must match the table grid passed to the
  operator (`ExplicitMomentum::ExplicitPairTerm` has the same guard), so
  blocks from different meshes cannot be mixed silently.
- `buildExplicitTensorKernel(A, braBasis, ketBasis, table, terms,
  spinComponent=0, ketComponent=0)`: precomputes the independent orbital
  factors per (t, permutation q, pair k, bra shape i, ket shape j)
  (normalized physical fm^-2 widths) and stores the basis widths and ket
  directions. The quadratic ket source gives
  `-2 w^c : (alpha_b p' + alpha_k p)^2`; the pair-angle spin-angular
  trace reduces to single-sphere Gaunt projections and the scalar
  spectral angular factors `4π i_L(c p' p)`, L<=max(lp,l)+2; the spin
  trace norm is `Tr(S_c^2)=15/(32 pi)`. Mismatched spin/ket components
  are a rotational diagnostic and vanish; all five diagonal components
  are equal.
- `explicitTensorPrimitive(kernel, braBasis, braSpace, ketBasis,
  ketSpace, component)`: (braSpace.dim*braBasis.shapes) x
  (ketSpace.dim*ketBasis.shapes) real primitive matrix (index
  dim*shape+internal), normalized `(1/A!) sum_q sum_k` with signed
  permutation, `S^c_k P^t_k` and pair isospin projectors. The basis
  widths/directions and kernel orbital size are validated against the
  stored kernel; a mismatched same-shape basis or malformed kernel throws.
  The real L=2 components c=2,4 (yz, xy) carry a phase i so the matrices
  are real; the L=2 overlap/H0 matrices are unchanged.
  `explicitTensorApply(...)` is the `PrimitiveApply` adapter for
  `blockMatrix`/`applyBlock` with `explicitSectorMap` maps (L=0 bra, L=2
  ket; the five components share the L=2 map); `explicitTensorTransition(...)`
  builds the kernel and returns the adapter.
- References in `TestExplicitTensor`: A=2 reduction to
  `pairOrbitalOperators` (exact ratio `-CG(2 0 1 1|1 1)=-1/sqrt(10)` for
  the product M_S=1 state with m_l=0; normalization otherwise unity),
  independent position-space separable SD+DS reference evaluated by
  product Gauss-Hermite quadrature over the pair/spectator roles
  (A=2,3 all q/k and an A=4 selected q/k, worst ~2e-11), independent
  single-sphere angular reference for P/F/G channels with t=1 and
  c=0..4 (3P0, 3P2-3F2, 3D3-3G3, 3F2; ~2e-15), one-sided vs explicit
  (A!)^2 two-sided permutation sum (A=3 separable, 0 discrepancy to
  quadrature), Blocks adapter/transpose, selection rules (s=0, 3S1 S-S
  zero; 3P0/3P1/3D3-3G3 nonzero), rotational component diagnostics
  `T_{cc'}~delta`, M_S/M_T independence of the summed strength, and
  kernel basis/size/term-grid rejection.
- Physics exit (analytic power-2 Lambda=600 MeV OPE tensor + S-D contact,
  trapped kinetic H0, trap 20 MeV): triton E0=72.888030 MeV,
  E2=-17.611780 MeV; alpha E0=106.196515 MeV, E2=-31.907528 MeV;
  triton S'=1/2 and alpha S'=0 forbidden channel contributions <1e-32.
  Direct diagonalization of the coupled L=0/L=2 **off-diagonal** block
  at lambda=0.02 and 0.01 gives E2 errors 1.35e-3/3.38e-4 (triton) and
  3.52e-3/8.81e-4 (alpha), decreasing by 4 with lambda -> 0. The L=2
  diagonal block of W_T is not built by `ExplicitTensor` and first enters
  at O(lambda^3), so this is a check of the second-order off-diagonal
  coupling rather than full `H0 + lambda W_T` diagonalization. The
  MMWLY W2 producer smoke gives triton E2=-0.688318 MeV and alpha
  E2=-1.510190 MeV.

### Perturbation-theory engine (P6a)

`Perturbation.h/.cpp` is the dense retained-space core for
\(H(\lambda)=H_0+\lambda W_1+\lambda^2 W_2\) ([eq:cg-perturbation],
[eq:pt-expansion], [eq:pt-spectral], [eq:response-reduction],
[eq:response-solve], [eq:pt-hylleraas], [eq:pt-finite-difference]):

- `PerturbationResult` reports E0, E1, the direct W2 term, the iterated
  W1 term, E2 and cumulative energies separately (`hasW2` false marks the
  iteration of W1 only), `psi1 = Q R x` and the reference subtraction
  `d^T x`. Inputs are the retained orthonormal H0, unit reference, named
  source vectors `W_k|0>` and response ket columns; diagnostics are the
  reference residual, solve residual, retained gap, rejection of negative
  or near-zero curvature, source weight captured vs missed, exact
  symmetry zero vs insufficient basis, and the source split
  `T_ab = s_a^T x_b` with reciprocity. Response columns are normalized
  internally (E2 is invariant under ket rescaling, including columns
  spanning many orders of magnitude), and directions within
  `sqrt(overlap_tolerance)` of the reference count as dependent.
- The implementation evaluates orders `k <= 2` only (E1, `psi1`, E2;
  `psi2` and E3 are not formed). The reference is assumed isolated and
  nondegenerate within its symmetry block; degeneracy would need a
  reference subspace and effective Hamiltonian and is not treated.
- `perturbSecondOrderGeneralized` takes a nonorthogonal overlap and
  primitive operators/reference/response (congruence check; response
  kets must stay in the retained overlap range);
  `lowestPerturbedEnergy` diagonalizes the same-space model Hamiltonian
  with the reference couplings at +/-lambda (every W1 element not
  coupling the reference enters only at O(lambda^3) or higher);
  `retainedEigenSystem`,
  `generalizedLowestEigenvalue`, `RetainedBlock`/`directSumRetained`
  assemble and diagonalize retained spaces.
- `ExplicitSpin::explicitSectorStates` exposes the retained map, H0 and
  eigenpairs of an explicit (S,T) sector (shared primitive builder with
  `solveExplicitSpinSector`): trapped kinetic H0 for a zero-strength force
  with range 1 fm, or the spin-local H0 force in the reference sector
  (L=0, or L=1 or L=2 for A=3,4) and the L=2 response sectors used by L=0
  tensor/pair-wave sources.
- Tests in `TestPerturbation`: four plan vectors (E2 -1.25 with W2, -1.5
  iterated; missing excitation -0.25; nonstationary residual 0.2
  re-solved E1 -0.196116; signed interference -0.125/-1.125) in
  orthonormal and congruently transformed bases; central-difference
  sweeps; response edge cases (ground state in R, identical/dependent
  kets, unnormalized kets and scaling invariance across nine orders of
  magnitude, reference subtraction, empty response, nested response
  spaces R_k = {e1..ek} with exact partial sums -0.5/-1.5/-5/3); analytic
  A=2 3S1-3D1 two-state E2 = -w^2/gap
  (-15.460626 MeV) vs diagonalization; and the A=3,4 explicit-sector
  benchmark with the P5 tensor (reference sector plus allowed L=2
  channels, S'=3/2 triton and S'=2 alpha; forbidden S'=1/2,0 sources
  <1e-12). Trap-only H0 reproduces triton E0 72.888030/E2 -17.611780 MeV
  and alpha 106.196515/-31.907528 MeV with spectral sum = projected solve
  = +/-lambda model (errors 1.8e-3/4.6e-4 triton, 5.0e-3/1.2e-3 alpha,
  4x scaling, tracked overlap > 0.9998); truncated responses are monotone
  with captured weight nondecreasing and missed source weight reported;
  the actual forbidden-channel source is fed into a two-block space and
  flagged symmetry zero; the spin-local H0 variant gives triton
  60.677795/-18.056981 MeV and alpha 81.975689/-42.352588 MeV.
- R38: numerical Taylor expansion gates ([eq:taylor-projection]);
  `TestTaylor` (engine on analytic functions and the pole radius scan;
  roundoff-floor settling of the M ladder; toy E2/psi1/observable; triton
  E1-path E0/E1/E2, psi1, rho and proton insertions and first-order radii
  against 2<0|O|psi1>, max error 7.0e-10 at radius 0.5 M 16, psi1
  agreement 6.1e-16).
- P6c-1: explicit-sector perturbation driver and first-order observables
  ([eq:pt-expansion], [eq:point-proton], [eq:charge]);
  `TestPerturbativeLevels` (SU4 sector degeneracy and native SU(4) parity,
  trap-0 regression table with OPE + contacts in W1, weak-W1 rows (x0.1)
  with the model iterate E(1) against E0+E1+E2, shared L=2 channel blocks
  (split tensor groups) and W2 tensor deferral, Taylor-gated E/psi1/radius
  coefficients, +-lambda radii, pair-density insertion, nested 2->5 shape
  trend, tolerance and response keep report).
- P6c-2a: operator inventory and ordering prescription (O33 data model):
  `OperatorInventory` (SU(4)-study and PPI-inspired prescriptions,
  H0/W1/W2 placements with plan defaults, configurable 4NF placement,
  single-placement/double-counting/FittedShift validation, canonical
  ordering record, C0 spin and projector/contact conversions);
  `TestOperatorInventory` (conversions and separable-table anchor, the
  SU(4)-study inventory reproducing the R39/R40 triton/alpha regression
  rows through the driver, validation rejections, table manifest/hash,
  and PPI-inspired ordering/record; the PPI driver path is covered by
  `TestPpiH0`).
- P6c-2b: PPI-inspired H0: `SeparablePairForce` explicit-sector separable
  singlet/triplet NN pair force (analytic L=0 and L=2 matrices, same-range
  equal-strength SU(4) limits against the SU(4) solver path), scalar
  separable 2..4-body projectors in H0 (L=0 and L=2,
  [eq:quadratic-pair-element]), `momentumExplicitQuadraticPairOperator`
  (L=2 diagonal kernel for l=0 momentum-table blocks),
  `PerturbativeSectorSpec::separableH0`, `sectorSpecFromInventory` PPI
  path; `TestPpiH0`. R42 also fixed the tensor transition width convention
  (physical B/R^2 bases in `PerturbativeSector` and the Taylor/perturbation
  tests; width discriminator added).
- R51 (audit of R44-R50): R51a-1 fixture fidelity and BasisGen parity
  (legacy n-alpha cluster construction and channels, corrected
  `clusterPairSources`, faithful `svm` output metadata, 64-bit seeds);
  R51a-2 shape interface (`basis import`, `--add-shapes`,
  `svm --candidates [--native-stream]`) and build-time code provenance
  (`--version`; `code_version`/`code_commit` in records, fixture comment,
  checkpoints); R51b SVM/response semantics (checkpoint v2 validation and
  history restore, Converged/Stagnated semantics, per-source response
  criterion, incremental Cholesky, opt-in full comparison); R51c docs,
  register and note. Remaining plan-sec.-10 gates are tracked in O24/O37.
- R52 (O24 trapped channels): reference SVM extended to A=5,6 (SU(4)
  trapped paths) with `SvmOptions.ell` (A=5 S/P), trap-dependent retained
  Hamiltonian, A=6 primitive normalization scale and 1e-8 floor;
  `spatialCandidateRows` supports A=2..6 with ell; CLI `svm` accepts
  n-alpha/a6 fixtures (keeps the alpha block and `channel both`/`0+ [42]`,
  `--channel S|P` for n-alpha, records `svm_channel`); fixed-vs-SVM rows
  on trapped channels in `TestProductionBasis` (shapes/rank/E in MeV):
  n-alpha S fixed 36/17 -25.850709, fixed@SVM 15/9 -25.720557, SVM 15/14
  -25.851635; n-alpha P 36/21 -27.409696, 23/15 -27.070967, 23/18
  -27.409004; a6 [42] fixed 18/18 -28.209400, fixed@SVM 14/14 -20.860148,
  SVM 14/14 -27.351975 (budget-limited selection of the 8-shape pool).
- R53 (O24 seed repeats and observable tolerances): `SvmOptions
  .observableTolerance` (fm, spatial path A=2..6; explicit spin-local
  rejects it) and `SvmResult` matter-radius tracking
  (`initialMatterRadius`, `finalMatterRadius`, `acceptedRadii`,
  `observableConverged`: last accepted radius change within tolerance);
  checkpoint stores/restores accepted radii; CLI `--observable-tolerance`
  and `--seeds S1,S2,...` (runs each seed, writes the lowest-energy basis,
  record `seed_repeats=<seed>:<E>:<shapes>,... seed_spread=<max-min>`,
  `matter_radius_fm`, `observable_converged`, `observable_tolerance`);
  `TestSvm` checks radius parity with `solveNucleus` (1e-8 rel), loose/tight
  tolerances, explicit-path rejection, 3-seed deterministic repeats at a
  3-ket budget (E -8.168265..-8.057631, spread 0.1106 MeV) and CLI
  `--seeds`/`--observable-tolerance` records.
- R54 (O24 excited-state objective): `SvmOptions.targetLevel` selects on
  the variational subspace objective (sum of the lowest targetLevel+1
  retained eigenvalues) in both the spatial (extended generalized
  eigenproblem) and explicit spin-local paths; `initialEnergy/finalEnergy`
  report the target-level eigenvalue and `initialObjective/finalObjective/
  acceptedObjectives` the subspace trace; checkpoint stores the objective
  and accepted objectives; CLI `svm --level K` and record fields
  `target_level`, `subspace_energy`. `TestSvm` spatial E1 13.651686 ->
  3.336984 MeV (objective 5.734172 -> -4.815363, monotone) matching
  `solveNucleus` levels 0/1 and explicit spin-local E1 1.233612 -> 1.071233
  MeV (objective -6.893991 -> -7.443326) matching `explicitSectorStates`.
- R55 (O24 new response candidates): `selectResponseShapes(baseSpec,
  candidates, options)` appends each candidate L=2 shape (widths and
  directions) to `basis2`, rebuilds the trial system (L=2 channel blocks
  and all W1 pair/tensor sources via `buildPerturbativeSystem`) and takes
  the greedy gain as the drop of the rebuilt full retained-space E2Iter;
  accepted systems are cached, the final enlarged system is passed
  through the retained-ket response SVM and solved with
  `solvePerturbativeSystemWithResponse`; `maxShapes`/`gainTolerance`/
  `compareWithFull` statuses as in the ket selector. `TestResponseSvm`
  triton benchmark: base E2Iter -1.132974, one new shape -1.919544, two
  new shapes -2.381080 (full base+all shapes -2.381080, Converged). CLI
  `--response-candidates FILE` (job key `response_candidates`, fixture
  basis as candidate shapes) runs shape selection plus ket selection and
  records `response_shapes_status/selected/candidates`;
  `TestCli` SU4 run E2Iter -1.999998 MeV (base pin -0.970023).
- P8c: production-basis hand-off: `TestProductionBasis` (34th default
  test, ~4.6 s with R104 production rows) exercises native `compactBasis`/`trialShapes` reference
  SVM selection against fixed-basis solves at full and equal dimension for
  A=2..4 SU4 and spin-local explicit A=3, and the response-SVM budget
  table (5/10/20/unlimited ket selections vs full P6 E2Iter);
  docs/testing publishes the small production-style convergence table
  and warns that these are
  reproducibility/convergence gates, not fitted production tables;
  committed legacy `examples/*.csv` remain on fixture replay. P8 is
  complete for native generation + reference/response SVM; P9/P10 remain.
- P8b-2: response SVM integration: `solvePerturbativeSystemWithResponse`
  takes an explicit response matrix/column count; perturbative CLI flag
  `--response-svm` (job key `response_svm`) selects `selectResponseSvm`
  and solves with the selected response; perturbative CSV gains columns
  `response_svm` (off/converged/stagnated/budget-exhausted) and
  `response_svm_kets` (27 columns total); records add `response_svm=on|off`
  and for selected runs `response_svm_status`, `response_svm_kets`,
  `response_svm_candidates`; TestCli response-SVM run checks E2 pin
  -0.970023 and record/CSV fields; TestResponseSvm checks selected
  `solvePerturbativeSystemWithResponse` radii/E2 equal the full driver.
- P8b-1: response-state SVM (`ResponseSvm.h/.cpp`):
  `responseCandidatesFromBlocks` (orthonormal candidates from the retained
  reference complement and L=2 channel blocks; optional reference-sector
  excited exclusion), `selectResponseSvm` (Hylleraas functional
  `F=-s^T A^{-1}s`, exact rank-one gain formula checked against direct
  minimization at every accept, deterministic greedy nested selection,
  full-space driver comparison), `TestResponseSvm` (33rd default test,
  ~0.9 s: 87 candidates for the triton tensor benchmark, 5-ket E2
  -0.461647408 = direct solve, full-selected 28 kets E2 -1.132973563 =
  full driver, candidate orthonormality/block-0 exclusion).
- P8a-3: spin-local/explicit reference SVM and trapped native families:
  `explicitReferenceSvm` evaluates full accepted-basis candidates for
  A=3,4 explicit (S,T) sectors (block update; strictly lowering candidates
  accepted; checkpoint/restart), CLI `svm` supports spin-local trial
  fixtures and writes a v4 sector line; R86 extends the same interface to
  A=5,6 spin-local cluster states (`clusterSpinReferenceStates` in
  `Solver.h/.cpp`; physical fm^-2 widths, trap included, A=5 `ell=0/1`,
  A=6 `ell=0`, scalar terms and L=0 1S0/3S1 NN tables); CLI `svm n-alpha`
  and `svm a6` accept spin-local fixtures and `--candidates`; `trialShapes`
  emits anisotropic physical widths for A=5,6 (isotropic widths have zero
  antisymmetrized cluster overlap). `BasisGen` adds `clusterBasis`
  (A=5 cluster products diag(B_alpha, h/K), x4 directions),
  `clusterPairSources` (local/separable pair Schur projection),
  `alphaSubset` (greedy variational alpha selection over h samples),
  `clusterCore` (compact alpha pool + trap widths + subset selection) and
  `a6Basis` (A=6 [42] trap oscillator seeds, alpha-core/relative-width
  cluster products, compact correlated families); `basis` supports
  n-alpha/a6 with an alpha reference basis in the fixture.
  `TestBasisGen` adds cluster/paired/clusterCore/a6 SPD and count checks
  plus n-alpha/a6 CLI fixture smoke; `TestSvm` adds spin-local explicit
  SVM vs `explicitSectorStates` and spin-local CLI `svm` record/sector;
  R86 adds A=5 S/P and A=6 L=0 cluster spin-local SVM parity with
  `clusterSpinReferenceStates`, `solveNalpha`/`solveA6` and CLI
  `basis import --kind spin-local` -> `svm` runs. R94 adds A=5,6 dense
  quadratic D/SD cluster reference SVM (`runClusterL2ReferenceSvm`,
  v5 `l2Basis` output/checkpoints, CLI `svm n-alpha|a6 --channel D|SD`).
- P8a-2: reference-state SVM (`Svm.h/.cpp`): `spatialCandidateRows`
  (candidate overlap/Hamiltonian rows against accepted shapes from the
  union spatial kernel; equal to full `spatialMatrices`/`spatialOperators`
  to 0.0 in tests), `referenceSvm` (exact extended generalized-eigenvalue
  scoring, residual/dependency rejection, full-space energy recheck,
  nested-span diagnostic `spanChanges`, deterministic finite-pool greedy
  acceptance, checkpoint/restart), CLI `svm` subcommand writing the
  accepted fixture (generator `native-svm-v1`) and optional SVM record;
  `TestSvm` (32nd default test, ~1.3 s including CLI): candidate-row
  parity, A=3/A=4 SVM vs direct `solveNucleus` and nested rejection of an
  A=4 cutoff-changing shape, partial budget, dependency/stagnation,
  checkpoint/restart parity and deterministic repeat, SU(4) many-body
  terms, CLI fixture/record smoke.
- P8a-1: native basis generation (`BasisGen.h/.cpp`): `seedFrequency`
  (deterministic bounded minimization of the spherical Gaussian energy),
  `compactBasis` (A=2..6 prescribed + splitmix64 pair/compact families;
  actual emitted length frozen, nested extension property),
  `trialShapes` (spin-local X/R families with Halton points; R215 adds
  deterministic L=1/L=2 directions), CLI `basis` subcommand writing
  fixture v4 with `generator`/`generator_family`/`generator_seed`/
  `generator_requested` fields and solver run-record provenance;
  `TestBasisGen` (31st default test, ~0.14 s: 12 legacy
  seedFrequency references worst rel 2.4e-7, SPD/determinism/nested
  extension, CLI fixture write/read + solve parity + provenance, invalid
  option exits). Fixture replay remains the legacy reference control.
- P6c-3: perturbative CLI/CSV/record (O33): `readOperatorInventory`
  (`gausscode operator inventory v1` text format, relative NN-table paths
  read with `readNNTable`, ordering defaults and validation),
  `OrderingSummary`/`orderingSummary` (record/CSV ordering fields),
  `PerturbativeRow`/`perturbativeCsvHeader`/`writePerturbativeLevels`
  (27-column CSV with E0/E1/W2/direct/iterated/cumulative and radius
  corrections), CLI `--inventory` and job key `inventory` triggering the
  explicit-sector driver, `--pt-solver dense|cg`, `--pt-cg-tol`,
  `--pt-cg-max-iterations` (job keys `pt_solver`, `pt_cg_tol`,
  `pt_cg_max_iterations`), and run-record fields `mode=perturbative`,
  `inventory_sha256`, `prescription`, `iterated`, `w1`, `w2`, `4nf`,
  `iteration`; `TestCli` P6c-3 coverage (SU4 job+CG triton/alpha pins,
  W2 placement, PPI triton pins, errors).

### Sources and conjugate-gradient solver (P6b)

`Perturbation.h/.cpp` P6b adds reusable sources and the iterative solve
(plan sec. 8 P6b):

- `SourceTerm {name, braBlock, ketBlock, op, operatorId, braBasisHash,
  ketBasisHash}` follows the Blocks convention (`op` maps ket-block
  primitive coefficients to bra-block matrix elements;
  `Blocks::transposedPrimitiveApply` gives the reverse orientation for a
  transition stored as bra<-ket). On the bra block the source is
  `C_bra^T op(C_ket z_ket)`. A zero `SourceTerm` basis hash is accepted
  only when the block map has no registered basis; otherwise the term
  hashes must equal the block's `MetricMap::basisHash`
  (`basisFingerprint(Basis)` in `MetricMap`), so an operator built for a
  different primitive basis is rejected. `operatorId` identifies the
  operator including strength, regulator and table parameters.
- `buildSources(space, state, terms, cacheKey, cache)`: `state` is an
  embedded retained vector (the reference for E1 and the direct W2
  expectation, `psi1` for W1 on a corrected state); terms sharing a name
  are summed into one source (all channels of a total operator), and a
  vanishing ket slice is skipped without a provider call. `SourceSet`
  reports the sources, the provider evaluation count and cache hits.
  `SourceCache` keys entries by the caller's registry string (basis,
  state, regulator, quadrature IDs), the source name and the per-term
  `(operatorId, braBlock, ketBlock)` signature; a cache requires a
  non-empty `operatorId`, and entries store an FNV-1a fingerprint of the
  state vector and space layout that refuses a key reused for a different
  state (single-threaded, unbounded; clear it when changing parameter
  sets).
- `PerturbationOptions.solver {Dense, ConjugateGradient}` (`cgTolerance`
  1e-12, `cgMaxIterations` 0 = `4 mr + 32`): CG applies the whitened
  operator `C_Q^T A_Q C_Q` through `R`, `H0` and `C_Q` without forming
  `A_Q` or `A'`; it rejects non-positive `p^T A' p`, and reports
  `iterations`, the true whitened residual, `minGap` (the smallest Ritz
  value of the final Krylov tridiagonal, an upper estimate of the true
  gap). `certifyGroundState(space, reference)` adds a block-wise
  ground-state certificate (the reference is the lowest, nondegenerate
  eigenstate of its single supporting block and every distinct response
  block's lowest eigenvalue lies above E0; cost `sum rank^3` per distinct
  block). The `perturbSecondOrder(space, ...)` overload runs that
  certificate for CG (closing the Krylov-subspace blind spot), reports
  its lower bound as `certifiedGap`, and `solutionErrorBound = eta / gap`
  uses the certified gap when present (rigorous), the dense `minGap` in
  the dense path, or the CG Ritz estimate in the raw core overload. The
  dense path is unchanged and exact for curvature diagnostics.
- `aggregateSourceSplit(result, groups)` sums `T_ab` into group blocks
  (e.g. the pi/SD 2x2); `trackedBlock(space, state)` returns the block
  carrying the largest weight.
- Conventions: explicit-sector matrices use X/R widths `B`; the
  momentum-space pair operators take physical widths `B / R^2` for the
  spin-local range `R` (the normalized-primitive overlap is invariant
  under the uniform scaling; checked to <1e-12); the explicit tensor
  transition kernels use those physical bases too (R42 fix: the tensor
  kernels had been built with the dimensionless X/R widths, which gave a
  different tensor E2).
- Tests in `TestPerturbation`: provider evaluations 41 = 1 central + 2 x
  20 tensor channels, cache hits (0 evaluations), a different registry
  key recomputes, a changed `operatorId` gets a new entry (1 evaluation,
  2 hits, E1 doubles), empty `operatorId` with a cache, basis-hash
  mismatch and zero hash against a registered block are refused, and a
  key/state mismatch is refused; the transposed tensor provider equals
  the P6a blockMatrix transpose source (<1e-12) on a nonzero channel
  (M'=-1/2, c=1; source > 1e-6); E1 path (triton, spin-local H0 + central
  OPE + tensor OPE + S-D contact): E0 60.677795, E1 3.900978, E2
  -0.321656 MeV, split central -0.012454, OPE tensor -0.320989, SD
  -0.000112, 2 x cross 0.011900 MeV (pinned), central-tensor cross terms
  zero by L selection, spectral sum = projected solve, tensor-only and
  combined solves match the split; the same central OPE built with the
  X/R widths gives a different E1 (> 1 MeV contrast, 39.73 vs 3.90 MeV),
  and the tensor kernels built with X/R widths instead of physical B/R^2
  give a different E2 (-18.498880 vs -0.321656 MeV, width discriminator);
  direct W2 expectation 1.950489 MeV (= 0.5 E1) and W1 on psi1 (41
  provider calls, central slice equals applyBlock); certificate tests
  (diag(0,2,4) gap 2, two-block gaps 1 and rejection below E0, certified
  CG/dense agreement and excited-reference rejection for both solvers);
  CG on toys (2 iterations, Ritz gap 2, iteration-cap and
  negative-curvature rejection, symmetry-zero zero iterations), on the
  A=3,4 benchmarks through the certified overload (4 iterations, E2
  matches dense, certified gap equals the dense gap for complete
  responses, loose tolerance respects the eta/certified-gap bound) and
  the E1 path (11 iterations, 8 loose, |dE2| 5.6e-12 <= 1.2e-5); the
  tracked +/-lambda state stays in block 0 (weight > 0.99); A=4 4-shape
  response (dim 216, response 215): dense 44 ms vs CG 13 ms (8
  iterations), E2 -38.760622 MeV (pinned).

### Numerical Taylor expansion gates (R38)

`Taylor.h/.cpp` ports fdv2's NTE sampling engine (`script/nte/samples.py`)
and applies it to the retained model Hamiltonian ([eq:taylor-projection]):

- `taylorProject(f, order, radius, ladder, tolerance)` samples the
  complex circle `x_j = r exp(2 pi i j/M)` (M ladder 8/16/32/64 by
  default), projects `c_k = (1/M) sum_j f(x_j)/x_j^k`, stops when
  successive rungs agree within tolerance, and reports per-coefficient
  errors (last rung difference or eps max|f| / r^k).
- `taylorScan(f, options)` scans radii: a settled candidate must
  reproduce `f(0)` as `c_0` (rejecting circles that enclose a pole and
  return Laurent coefficients), and the largest radius whose coefficients
  agree with the next smaller one is returned with cross-radius error
  bars; no agreeing pair throws.
- `retainedModelSample(h0, dim, reference, sources, directW2, complex x)`:
  builds the complex symmetric model `H(x)` of `lowestPerturbedEnergy`,
  solves with `LAPACKE_zgeev`, picks the branch with the largest
  `|<0|psi>|` and normalizes `<0|psi(x)> = 1`; `energy` is the eigenvalue
  and `psi` the intermediate-normalized eigenvector.
- `retainedHamiltonianSample(h0, dim, w1, w2, reference, complex x)` (R85):
  exact full retained matrix sample `H(x) = H0 + x W1 + x^2 W2` for any
  dense symmetric retained `W1`/`W2`, sharing the same `zgeev` branch
  selection and intermediate normalization. It verifies many-body W1/W2
  sources where the rank-one model only sees `W1|<0>|` and `<0|W2|0>`.
- `TestTaylor` (27th default test, ~1 s): engine on `exp(a x)` and
  `1/(1-x)` (coefficients to 1e-10, pole radius scan picks r=0.4,
  single-rung unsettled, roundoff-floor settling, validation and
  no-settled-pair error); toy model E2 -1.25, psi1 difference 2.7e-16,
  observable delta O -1; triton E1-path space: E0/E1/E2 =
  60.677795/3.900978/-0.321656 MeV, psi1 max difference 6.1e-16 (max
  |psi1| 0.021), radius 0.5 M 16, max error 7.0e-10; rho and proton
  insertion coefficients match 2<0|O|psi1> (delta rho 0.001782, delta
  proton 0.000552) and give first-order radii r_m 2.133783 -> +0.000593
  fm and r_pp 2.094839 -> +0.000562 fm (triton E1-path basis).

### Perturbation driver and first-order observables (P6c-1)

`PerturbativeSector.h/.cpp` turns the retained-space core into a
sector-level perturbation driver for explicit A=3,4 sectors (plan sec. 8
P6c); `Perturbation.h` gains the observable helpers:

- `firstOrderObservable(space, reference, psi1, o0Sources, o1Expectation)`
  evaluates `delta O = <0|O1|0> + 2 Re <0|O0|psi1>` with `O0|0>` built
  through the source builder (general insertion path: matter/proton
  radii, pair densities on any block). `radiusCorrection(r2, delta r2)`
  returns `r = sqrt(r2)` and `delta r = delta r2 / (2 r)` for positive
  mean-square radii.
- `SectorOperatorGroup {name, operatorId, pairTerms, tensorTerms}`: pair
  terms are diagonal kernels on one table, evaluated with
  `ExplicitMomentum` on the physical widths `B/R^2` derived from the
  sector basis (L=0/1/2 dispatch); tensor terms are `ExplicitTensorTerm`
  transitions on one table. Terms of a group sum into one source name;
  every piece keeps its own strength. `buildPerturbativeSystem(spec)`
  builds the retained space: for an L=0 reference, the reference block
  plus one shared set of allowed rank-2 L=2 channels
  `|2S - 4| <= 2S' <= 2S + 4` over M', c, to which every W1 tensor group
  attaches its sources so multiple tensor groups interfere correctly;
  for A=3/4 L=1 or L=2 references, only the reference block (central L'=L
  sources; tensor/pair-wave/non-S-wave pair terms are rejected and L'≠L
  response is parked in O57). The builder also embeds the reference,
  forms the full retained response complement, W1 sources and direct W2
  expectation (reference-block pair terms only). W2 tensor terms have no
  second-order direct piece: they are validated and counted in
  `w2DeferredTerms` (entering at third order) without adding blocks. It
  validates tables, bases and the spin-local force and requires the
  reference to be the lowest retained state.
- `solvePerturbativeSystem(system)` runs `perturbSecondOrder` (the
  certified `RetainedSpace` overload) and adds the radii: r_m =
  sqrt(<rho^2>/A), point proton radius only for physical isospin content
  (A=3 T=1/2, and r_pp = r_m for A=4 T=0), charge radius through
  `oneBodyChargeRadius` with the linearized correction
  `delta r_ch = (r_pp / r_ch) delta r_pp`; field amplitudes are X/R units
  scaled by `rangeFm^2`. `perturbSector(spec)` is build + solve.
- Regression table (`TestPerturbativeLevels`, 28th default test, ~5 s):
  trap-0 two-shape rows with unfitted demonstration couplings; these are
  regression pins only, not converged physics numbers. Full-strength W1 =
  static OPE (Lambda 600 MeV, power 2) + two-derivative contacts with
  C2s = C2t = -0.5, C2SD = +0.3 MeV fm^5; no W2 (flagged iteration of
  W1). Rows: triton SU4 E0 -5.137711, E1 3.577105, E2 -0.970023 MeV,
  r_m 2.14446 (+0.013336), r_pp 2.14446 (+0.013336), r_ch 2.26003
  (+0.012654) fm; triton spin-local -5.557705/3.594767/-1.196266, r_m
  2.16265 (+0.011188), r_pp 2.01965 (+0.012110), r_ch 2.14196 (+0.011418)
  fm; alpha SU4 -16.611703/7.177907/-2.150025, r_m = r_pp 2.26656
  (+0.013855), r_ch 2.40038 (+0.013083) fm; alpha spin-local
  -17.138828/7.182577/-2.726461, r_m = r_pp 2.27867 (+0.012288), r_ch
  2.41182 (+0.011609) fm. Weakly perturbative with the physical-width
  tensor kernels (R42): |E2| ~ 0.2|E0|, E2/E1 ~ -0.27, and the E(x)
  Taylor series settles out to radius 0.8 (the R39/R40 values -54.7 MeV
  etc. came from tensor kernels built with the dimensionless X/R widths).
  Weak-W1 rows (all term strengths x0.1; E1 x0.1, E2 x0.01, delta r
  x0.1): triton SU4 0.357710/-0.009700 sum -4.789701 vs model E(1)
  -4.789825 (0.12 keV); triton spin-local 0.359477/-0.011963 sum -5.210191
  vs -5.210356 (0.17 keV); alpha SU4 0.717791/-0.021500 sum -15.915413
  vs -15.915829 (0.42 keV); alpha spin-local 0.718258/-0.027265 sum
  -16.447835 vs -16.448438 (0.60 keV); Taylor scans of the weak SU4 rows
  accept radius 1.5 (M 16, max error 8.0e-11/1.0e-9) and match E0/E1/E2.
  E(x=1) is the iterate of the reference-column model, exact through
  O(x^2), not the lowest eigenvalue of H0 + W1. SU4 check:
  spin-off (S,T) partners degenerate ([21] triton 10.353009628 for
  (3/2,1/2)/(1/2,3/2), in the (1/2,1/2) spectrum too; alpha (2,0)/(0,2)
  spectra equal to 2.8e-9) and the SU4 triton matches the native SU(4)
  path (-5.137711208 MeV).
- Gates in `TestPerturbativeLevels`: Taylor expansion of the triton and
  alpha SU(4) full-strength rows (radius 0.125, M 16, max error
  1.9e-11/2.4e-10; E0/E1/E2, psi1 and rho/proton coefficients match the
  first-order radii) and of the weak SU4 rows (radius 1.5, above);
  +-lambda h = 0.01 rho derivative 0.040249 vs direct 0.040252 and proton
  0.013416 vs 0.013417; pair-density insertion through the general path
  (delta O -0.008149) and O1 shift; split tensor groups (two half-strength
  tensorA/tensorB groups reproduce E2 -0.970023 at 21 blocks/dim 88 with
  cross source-split entries -0.227110 each); W2 tensor group:
  w2DeferredTerms 3, blocks/dim unchanged, e2Direct 0; W2 central group:
  e2Direct = E1 3.577105 and e2 = e2Direct + e2Iter; nested shape trend
  (triton SU4, trap 0) shapes 2..5: E0 -5.137711/-5.408707/-6.490312/
  -6.492309, E1 3.577105/4.434513/5.488797/5.478279, E2 -0.970023/
  -1.708877/-2.093762/-2.459762 MeV, delta r_m 0.013336/0.203121/
  0.280627/0.284474 fm (still not converged); tolerance 1e-10 identical;
  response keep 21/43/87 of 87 E2 -0.147565/-0.262324/-0.970023 MeV
  with delta r_m 0/0/0.013336 fm.

### Operator inventory and ordering prescription (P6c-2a)

`OperatorInventory.h/.cpp` is the plan sec. 7 operator inventory and
ordering data model (O33):

- `OrderingPrescription {SU4Study, PPIInspired, TableDriven}`,
  `InventoryPlacement {H0, W1, W2}`, `InventoryKind {NNCommon, NNSinglet,
  NNTriplet, Scalar3NF, Model4NF, OPE, DerivativeContact, FittedShift,
  NNTablePotential}` and `InventoryTerm {label, kind, channel, placement,
  fitted, strength, rangeFm, kappaFm2, regulator, source, shifts, table}`;
  `OperatorInventory.pieces` (`TablePieces {Incremental, Cumulative}`)
  selects the piece convention of table-driven inventories. The inventory
  is configured independently of the prescription; `applyOrdering` fills
  unset placements with the plan defaults: SU(4) study H0 = common NN
  strength + optional scalar 3NF + optional model 4NF; PPI-inspired H0 =
  independent singlet and triplet separable NN strengths + scalar 3NF,
  W1 = OPE, derivative contacts, fitted shifts (including any W1
  `FittedShift` of the scalar 3NF), model 4NF at W1; table terms keep
  their explicit placement. `setFourBodyPlacement` moves the single model
  4NF to H0 (iterated), W1 or W2; an iterated 4NF is listed in the
  record.
- Table-driven sets (P6d-1, R57): `TablePotential.h/.cpp` holds
  `TablePotentialSet` (designated H0/W1/W2 tables, labels and the
  incremental pieces `w1 = W1` or `W1 - H0`, `w2 = W2` or
  `W2 - W1`), `makeTablePotentialSet`, `tablePotentialSetFromInventory`,
  `tableDifference` (component-wise a - b on a shared grid, producer
  marked as a difference, text hashes cleared) and `tableCoverage`
  (default `orbitalL=0`: consumed 1S0/3S1/SD/DS/D3D1, 3P0, all generic
  `pw:` blocks with orbital l <= 6, and `scalar:<l>` blocks with l <= 6,
  ignored higher-l `pw:` blocks with max |entry|; `orbitalL=1` describes
  the separate L=1 reference H0 and marks only the H0 S-wave blocks
  1S0/3S1 consumed, reporting all P/D/F/scalar/`pw:` blocks as ignored).
  Validation requires identical grid, channels, preset, regulator,
  gaussian_power, nz, lambda_reg and physconst across the set, H0 S-wave
  content, and block compatibility for cumulative differences (the W1
  table is required with W2). `sectorSpecFromInventory`
  sets `spec.tables` and the driver appends the table groups (P6d-2,
  R58; see the table-driven H0 section below).
- `validateInventory` enforces unique labels, finite strengths and valid
  ranges/kappas, provenance strings, kind/channel/placement rules, the
  prescription term sets (SU4 study: one NNCommon, no singlet/triplet;
  PPI-inspired: one NNSinglet, one NNTriplet, one Scalar3NF, no NNCommon;
  table-driven: exactly one NNTablePotential in H0, at most one each in
  W1/W2, no NNCommon/NNSinglet/NNTriplet/Model4NF, optional Scalar3NF;
  NNTablePotential terms need an attached table, strength 1, no channel
  and an explicit placement), a single placement of every (kind, channel,
  shifts, placement) key (double counting throws), at most one Scalar3NF
  and one Model4NF, and FittedShift rules (shifts an existing fitted
  non-shift term of the same channel in an earlier placement, placed in
  W1/W2).
- `orderingRecord` is the canonical one-line record: prescription,
  iterated (H0) terms, W1 and W2 terms (labels sorted by label), model 4NF
  placement and `iteration=W1-only` (or `W1+W2` when W2
  is non-empty). SU(4)-study regression inventory:
  `prescription=su4-study; iterated=nn-common;
  w1=c2s,c2sd,c2t,ope-central,ope-tensor; w2=none;
  4nf=none; iteration=W1-only`. PPI-inspired with 4NF at W1:
  `prescription=ppi-inspired; iterated=3nf,nn-singlet-h0,
  nn-triplet-h0; w1=4nf,c2s,c2sd,c2t,cp0,
  ope-central,ope-tensor,shift-3nf,shift-singlet;
  w2=none; 4nf=W1; iteration=W1-only`.
- C0 and projector/contact helpers ([eq:projector-contact]):
  `singletTripletFromSpin` / `spinFromSingletTriplet` (C_0^s = C_s - 3 C_t,
  C_0^t = C_s + C_t; equal-strength limit = SU(4) common strength with
  C_s = g, C_t = 0) and `contactFromProjector` / `projectorFromContact`
  (C_0 = 4 pi (2/(pi Lambda^2))^{3/2} g = sqrt(2/pi) R^3 g, Lambda = 2/R;
  anchored to `separableTable` against the power-2 Gaussian leg regulator
  to 2e-16).
- `sectorSpecFromInventory(inventory, spec)` is the driver entry: it
  checks the H0 many-body terms against `spec.force.terms`, accepts the
  SU(4)-study common NN term against `spec.force` (spinMev = 0) and the
  PPI-inspired independent singlet/triplet separable NN terms as
  `separableH0` (with a zero-strength spin-local basis-scale force), and
  turns each W1/W2 OPE or derivative contact term (and FittedShift of
  those or of the separable NN terms) into one `SectorOperatorGroup` on
  the term's unit table scaled by its strength (OPE "central" -> 1S0/3S1
  pair terms, OPE "tensor" -> sd/ds/d3d1 tensor terms, contact
  "1S0"/"3S1" -> pair term, "SD" -> sd/ds tensor terms). R85 routes
  non-H0 `Model4NF` and `FittedShift` of `Scalar3NF`/`Model4NF` into
  `SectorOperatorGroup::manyBodyTerms` (body rank 4 or 3, base kappa and
  term strength). Both `DerivativeContact channel=3P0` and
  `OPE channel=3P0` map the table `p30` block to an L=1 `pairWaveTerms`
  source; malformed channels are rejected. Rejected with
  `std::invalid_argument`: H0 many-body terms missing from
  `spec.force.terms`, malformed OPE/contact channels, and table-coupled
  terms without an attached table.
- Gates in `TestOperatorInventory` (29th default test, ~1.2 s):
  conversions including the numerical separable-table/contact anchor; the
  SU(4)-study inventory reproduces the R39/R40 triton and alpha regression
  rows through `sectorSpecFromInventory` (5 groups; E0/E1/E2 and radii
  equal the direct two-group spec to 1e-8 and the pins); validation
  rejections (missing/duplicate/misplaced NNCommon, double counting,
  kind/channel/placement/provenance, force mismatch); 3NF/4NF H0 record and
  many-body-term mismatch rejection, 4NF placement H0/W1/W2 and record
  (W1/W2 drivers accepted, zero matrix on A=3); FittedShift rules and a
  W2 shift mapping; 3P0 and missing-table
  rejections; explicit W2 placement (e2Direct = the term's E1 expectation,
  e2Iter = base minus its quadratic-form share); PPI-inspired
  ordering/record (equal singlet/triplet strengths valid) and inventory
  table manifest/hash changes. R57 adds table-driven sets: ordering
  record, incremental aliasing vs cumulative element-wise differences,
  partial-sum tables round-tripped on disk back to the committed
  incremental tables (1e-12), coverage of `mmwly_600_h0` (5 consumed, 0
  ignored) and `ope_600_all` (at R57: 8 consumed, 10 ignored including
  the three diagonal D-wave blocks; after R64e all 18 blocks are
  consumed), and validation
  rejections (grid, channels, preset, regulator,
  gaussian_power, nz, lambda_reg, physconst, missing S-wave, cumulative
  without W1, difference block mismatch, reader pieces/placement errors).

### PPI-inspired H0 and explicit-sector separable projectors (P6c-2b)

- `ExplicitMomentum::momentumExplicitQuadraticPairOperator(A, basis,
  space, table, terms)` computes the L=2 diagonal explicit-sector matrix
  elements of l=0 pair table blocks (basis widths physical fm^-2,
  directions global vectors, same normalized-primitive layout as
  `buildExplicitSectorMatrices` with orbitalL=2). The pair momentum-space
  kernel of two quadratic primitives (partial Fourier transforms in the
  pair frame, [eq:quadratic-primitive], [eq:wick-moment]) is averaged over
  the two momentum directions; the Wick polynomial has a quadratic part in
  w (averages A, B, C, D built from i_0, i_0', i_0'') and the w^2 cross
  term -4 Cov (u_i^T w^2 u_j) whose averages use tr(w^2)/3 times i_0 and
  i_0' (scaled modified spherical Bessel series/closed forms); A=2 gives
  zero (rotational orthogonality), l>0 blocks are rejected.
- `ExplicitSpin`: `SeparablePairForce {singletMev, singletRangeFm,
  tripletMev, tripletRangeFm}` and `explicitSectorHamiltonian(A, basis,
  force, separable, twoS, twoT, h0Mev, pc, orbitalL)` (with
  `explicitSectorStates` overload) add analytic separable singlet (P^01)
  and triplet (P^10) Gaussian pair projectors (phi_R(r) =
  (2/(pi R^2))^{3/4} exp(-r^2/R^2), kappa = 4 (R/R_sep)^2 in X/R units)
  plus scalar separable many-body projectors from `force.terms` (body rank
  2..4, kappa_dimless = kappa_fm2 R^2): L=0 uses Projector.h
  `reducedElement`, L=2 the subset formula [eq:quadratic-pair-element]
  (zero for body rank = A with traceless w; generalized eigenvalues of the
  A=4 3NF L=2 matrix in [-0.80, 0] for g = -5 MeV).
- `PerturbativeSectorSpec::separableH0` selects the PPI-inspired H0; the
  reference L=0 and L=2 channel states are built with the separable pair
  force and `force.terms`; `sectorSpecFromInventory` accepts PPI-inspired
  inventories (zero-strength spin-local basis-scale force required;
  NNSinglet/NNTriplet strengths/ranges become `separableH0`; Scalar3NF and
  Model4NF H0 entries are matched against `spec.force.terms` by body rank
  3/4, kappa and strength; FittedShift of NNSinglet/NNTriplet
  becomes a W1/W2 pair group on the shift's attached unit separable table;
  perturbative Model4NF and 3NF/4NF shifts become many-body groups (R85);
  R97 maps `DerivativeContact channel=3P0` to the L=1 3P0 pair-wave
  source).
- O30/C A=5,6 cluster L=2 / SD reference SVM (R94):
  `SvmOptions::clusterChannel = "D"|"SD"` and `SvmOptions::l2Basis`
  select `runClusterL2ReferenceSvm` in `Svm.cpp` for the A=5,6 dense
  R92 quadratic/coupled reference (`clusterOrbitalReferenceStates`).
  Each candidate shape is appended to both the L=0 basis and the L=2
  basis (using an L=2 batch when supplied, otherwise deterministic
  fallback directions), scored by the retained eigenvalue/subspace
  objective, and accepted only when it strictly lowers the objective;
  checkpoints store the L=2 basis and the options hash includes the
  cluster channel. `SvmResult` carries `l2Basis`, `l2Rank` (retained
  orbital rank) and the target-state matter radius; CLI
  `svm n-alpha|a6 --channel D|SD` dispatches this path, writes schema-v5
  fixtures with the accepted `l2Basis`, and records `svm_channel`,
  `cluster_channel`, `l2_shapes` and `l2_rank`. `--nn-table` generic
  blocks are accepted for D/SD. API/CLI tests cover A=5/A=6 D/SD
  acceptance vs `clusterOrbitalReferenceStates`, direct
  `solveClusterOrbital` energy/radius parity, fallback directions,
  checkpoint restore, and CLI v5 fixture/record output.
- O30/C A=5,6 cluster perturbative SD response (R93):
  `clusterOrbitalReferenceStates` (Solver.*) wraps the R92 primitive
  orbital problem into retained `ExplicitSectorStates` with the same
  basis hash and trap convention. `PerturbativeSectorSpec::clusterChannel
  = "SD"` keeps the legacy nondegenerate single-component L=0 reference
  block and appends the full quadratic L=2 response block from
  `clusterOrbitalReferenceStates` (includeL0=false). Reference-block pair
  and many-body W1/W2 sources use the existing L=0 kernels; W1
  `pairWaveTerms`/`tensorTerms` build L=0<->L=2 primitive matrices via
  `buildClusterScalarQuadraticPairWavePotential` (slice the selected
  internal component, transpose to block 1<-0) and register `SourceTerm`s
  on the response block with per-block basis hashes. W2 cross terms are
  counted in `w2DeferredTerms`; `rhoBlocks` carry both block rho operators
  for first-order radii. Table-driven W1/W2 groups use
  `appendClusterTableGroups(..., coupledL2=true)` so generic blocks enter
  W1/W2. CLI `n-alpha|a6 --channel SD --inventory` dispatch this path;
  `--channel D` remains dense-only. Tests cover A=5/A=6 SD response E0
  matching the L0 driver, pair-source E1, A=5 selection-zero/A=6 nonzero
  cross E2, deferred W2, table-driven block sources and CLI SD rows.
- O30/C A=5,6 cluster L=2 pair-wave kernels and D/SD orbital solve (R92):
  `buildClusterScalarQuadraticPairWavePotential` (scalar L=0 <-> quadratic
  L=2, explicit L=2 component 0..4 in the phased real basis) and
  `buildClusterQuadraticQuadraticPairWavePotential` (quadratic <-> quadratic
  for arbitrary complex Cartesian weights, raw complex output) evaluate
  generic NN table terms `(lp,l,s,j,t)` over the explicit cluster pair
  transition blocks in the unnormalized physical cluster convention (no
  shapeScale or permutation weight; `clusterNNTableTerms` collects the
  named/pw/scalar table blocks); `clusterPairTransitionBlocksCached`
  shares the read-only transition blocks across the 25 component kernel
  calls of one solve. `clusterOrbitalProblem` assembles the
  dense coupled H0: L=0 spin-local/table block (when requested), five
  solid-harmonic L=2 diagonal spin-local blocks, and scalar-quadratic plus
  quadratic-quadratic table blocks mapped to the phased real L=2 basis; A=6
  applies the primitive scale F and 1e-8 floor, and the trap enters through
  the retained rho operator. `solveClusterOrbital` exposes channels `D`
  (L=2 only) and `SD` (coupled L=0/L=2) for A=5,6 with the alpha reference
  subtraction; `alphaGrounds` passes the NN table only when an S-wave
  1S0/3S1 block is present. CLI `--channel D|SD` (and the a6 job key
  `channel`) dispatch this path. Tests cover the A=5 scalar-quadratic
  selection zero and A=6 S=1,T=0/S=0,T=1 block selection, scalar-quadratic
  and quadratic-quadratic linearity, phased quadratic Hermiticity, D/SD
  solve shifts, basis/channel/force validation and CLI D/SD rows.
- O30/C A=5,6 quadratic L=2 cluster primitive foundation (R91):
  `buildClusterSpinMatrices(..., ell=2)` builds the unnormalized
  quadratic-global-vector cluster matrices (Y_20 solid harmonic,
  physical fm^-2 widths, directions required) for A=5 and A=6: overlap,
  kinetic (K factor), rho (fm^2), local-Gaussian central and sigma.sigma
  blocks, using explicit cluster permutation weights and
  `clusterPairBlocks` with `quadraticOverlap/Kinetic/Rho` and the
  pair-local shifted inverse. Tests verify dimensions, finiteness,
  symmetry, positive-definite overlap, and exact 16x scaling under
  direction doubling.
- O30/C A=5 higher partial-wave cluster tables (R88): `Cluster.h`
  exposes `ClusterPairTransitionBlocks` / `clusterPairTransitionBlocks`
  for general pair spin-isospin transitions |s ms'><s ms| P^t on the
  explicit A=5,6 cluster states; `ExplicitTensor.cpp` provides a generic
  `buildClusterLinearPairWavePotential(particles, basis, table, terms,
  component)` in the unnormalized physical linear-cluster convention,
  sharing the linear angular coefficients/pair spectral kernel and
  summing all terms over the cluster pair transition blocks. The
  3-argument A=5 P table entry now collects all named blocks (1S0, 3S1,
  3P0, SD/DS/D3D1), generic `pw:` blocks and `scalar:<l>` decompositions;
  `clusterSpinProblem` uses it on the A=5 L=1 path, and the cluster
  perturbative driver accepts `pairWaveTerms` there (rejecting them for
  A=5 S/A=6 L0). The dense quadratic L=2 and coupled L=0/L=2 orbital
  solves landed in R92, the coupled SD perturbative response in R93 and
  the L=2/SD reference SVM in R94 and PPI-inspired cluster perturbation
  in R95; R96 adds the A=5,6 cluster Stage B coupled reference
  (`buildClusterStageBSystem`, two retained blocks L=0 + quadratic L=2,
  H0 scalar-quadratic cross in H0, dense W1/W2 sources, block rho
  operators, certified gap, SVM/CLI `--iterate-tensor` support) and
  closes O30.
- O30/C A=5,6 cluster perturbation (R87): `buildPerturbativeSystem`
  dispatches `particles=5,6` to `buildClusterSpinPerturbativeSystem`.
  The H0 primitive matrices use `buildClusterSpinMatrices` plus scalar
  many-body terms (`buildClusterManyBodyPotential`) and S-wave 1S0/3S1
  tables (`buildClusterPairWavePotential` / A=5 linear counterpart), with
  the trap added before component slicing. Because the A=5,6 spin-local
  cluster H0 is block diagonal and degenerate across internal components,
  the driver extracts one component (`PerturbativeSectorSpec::
  clusterComponent`, default 0; A=6 0..2 = S=1,T=0 and 3..5 = S=0,T=1),
  rejects cross-component operators, canonicalizes the component block,
  and solves the usual retained second-order problem (response is the
  component retained complement). W1/W2 support `manyBodyTerms` and L=0
  1S0/3S1 `pairTerms` (linear for A=5 `orbitalL=1`), plus table-driven
  `w1`/`w2` S-wave table pieces; R88 additionally accepts A=5
  `orbitalL=1` `pairWaveTerms`/higher-partial-wave table pieces, while
  tensorTerms and coupled L=2 channels are handled by the SD path; Stage
  B (R96) uses the cluster coupled reference group for table-driven SD.
  `ExplicitSectorStates` carries the canonical `rho`
  operator and `solvePerturbativeSystem` reports the cluster matter
  radius (stored rho divided by R^2 then multiplied back by the shared
  radius pipeline). R93 adds the coupled `clusterChannel="SD"`
  L=0-reference/L=2-response path with generic table cross sources and
  deferred W2 cross terms. `TestCluster` covers A=5 S and P and A=6 L=0
  E0/E1/W2 direct/radius/source checks, table W1, SD response
  sources/radii, SU4-study inventory mapping (3NF shift + 4NF W1), A=5,6
  PPI-inspired separable H0/inventory parity and CLI n-alpha/a6 inventory
  runs.
- O33 many-body sources (R85): `ExplicitSpin::explicitSectorManyBodyOperator`
  exposes the scalar subset-projector primitive matrix; `SectorOperatorGroup`
  carries `manyBodyTerms`; `buildPerturbativeSystem` adds their block-0
  source for E1/E2Iter and W2 direct expectation in Stage A and diagonal
  L=0/L=2 retained blocks in Stage B (scalar operators preserve L and
  spin). `TestPpiH0` validates the primitive matrix against a
  `Projector::directElement` reference (1e-16), checks the embedded source
  against `C^T M C z`, W2 direct expectations, the 3NF FittedShift delta
  coupling, and direct full-`H(x)=H0+xW1+x^2 W2` Taylor/Cauchy-circle and
  finite-difference results on 2- and 3-shape alpha bases.
- `TestPpiH0` (30th default test, ~1.8 s): momentum-table L=0/L=2 kernels
  against the analytic separable matrices for independent singlet/triplet
  strengths and ranges (L0 8e-16, L2 7e-10 on glTailGrid(64,32,8); A=4 L2
  2e-10; A=2 L2 zero; l>0 reject); equal-strength SU(4) limits vs
  `solveNucleus` for triton (-6.654347842 MeV; +3NF -7.130167537) and
  alpha (-21.848213356; +3NF -23.793359005); 3NF L2 zero for A=3 and
  generalized eigenvalues in [-0.80, 0] for A=4; PPI-inspired triton
  through the driver (inventory with nn-singlet-h0 -17 MeV, nn-triplet-h0
  -9 MeV, 3nf -5 MeV kappa 2 fm^-2, iterated 4nf, W1 OPE + contacts +
  singlet shift): E0 -1.498567, E1 5.599964, E2 -1.606509 MeV, r_m 1.86052
  (+0.019945), r_pp 1.93765 (+0.025285), r_ch 2.06483 (+0.023727) fm;
  alpha: E0 -12.178106, E1 10.873217, E2 -3.353718 MeV, r_m 1.96591
  (+0.027699), r_ch 2.11881 (+0.025701) fm; record and rejections (missing
  many-body force terms, nonzero basis force; R85 adds perturbative 4NF
  W1/W2 and 3NF shifts, the independent L0 subset-element reference,
  embedded source/W2 checks and direct Taylor/finite differences).
- Tensor width convention (R42): `PerturbativeSector`, `TestTaylor` and
  `TestPerturbation` now build the tensor transition kernels with the
  physical bases B/R^2 (previously the dimensionless X/R bases, which gave
  wrong tensor E2: triton SU4 table -54.735776 -> -0.970023 MeV, E1 and
  radii unchanged; TestPerturbation E1-path -18.069435 -> -0.321656 MeV,
  split tensor_ope -0.320989, SD -0.000112, cross 0.011900; discriminator
  -18.498880 vs -0.321656). With the fix the full-strength rows are weakly
  perturbative and the E(x) series settles out to radius 0.8.

### Production-basis hand-off (P8c)

- `TestProductionBasis` (34th default test, ~4.6 s with R104): small native
  production-style bases:
  - SU(4) reference, with equal-dimension fixed control `fixed@SVM`:
    A=2 fixed 15/10 -0.575866664, fixed@SVM 12/9 -0.575056675, SVM 12/10
    -0.576119260; A=3 21/15 -8.173627091, 20/14 -8.173552834, 20/15
    -8.173627316; A=4 11/7 -28.715418391, 11/7 -28.715418391, 11/7
    -28.715418391;
  - spin-local explicit triton: fixed 15/18 -8.831189637, fixed@SVM
    13/16 -8.617888704, SVM 13/16 -8.838596134;
  - the SVM matches or beats the equal-dimension fixed control in all
    rows;
  - response SVM on the triton P6 tensor benchmark (87 candidates):
    budgets 5/10/20/unlimited give 5/10/20/28 kets, E2
    -0.461647408/-0.747795424/-1.025656899/-1.132973563 MeV, errors
    6.71e-1/3.85e-1/1.07e-1/2.22e-16 against full driver E2Iter.
  These are reproducibility/convergence gates on small bases, not fitted
  production tables; differences reflect retained-subspace selection
  under the relative overlap cutoff (and the response budget is not an
  error-free extrapolation). The committed legacy reference rows remain
  fixture-replay control; generated fixtures carry `native-basisgen-v1` /
  `native-svm-v1` / `native-import-v1` provenance in fixture/run records
  plus `basis_hash` and a version/commit comment. P8c closes the P8 split;
  the remaining plan-sec.-10 gates (trapped-channel fixed-vs-SVM
  comparison, seed repeats and observable tolerances, excited-state
  objective, new response candidates with source assembly) are tracked in
  O24/O37.
- Module/where rows: `TestProductionBasis` plus `PpiProduction.h/.cpp`
  (`ppiProductionFit`, `ppiProductionInventory`), the committed
  `cpp/tests/fixtures/ppi/triton_ppig400.txt` fixture, `TestTargetForces`
  (legacy target-force matrix), and `TestOperatorInventory`
  (`OPE channel=3P0` mapping).

### Legacy target-force matrix and production PPI fit (R100/R101)

- `TestTargetForces` (new default test): legacy target-force regression
  matrix across A=3..6 with pinned energies/radii/source
  names, A=3/4 W1 3NF `FittedShift` W1 source/level checks, direct dense
  S/P/D/SD parity, SVM initial-energy parity, `PpiProduction` inventory
  record/source checks (including `3nf-w1`) and table-driven Stage
  A/B zero-tensor parity.
- `TestProductionBasis` section 5 covers `PpiProduction` fit anchors
  (PPIG400 Gaussian PWA LECs, exact separable conversion, triton-fitted
  H0 scalar 3NF and W1 3NF shift `delta g3 = -8.976018381 MeV`),
  production inventory record/polynomial, committed triton fixture row,
  N=80 H0/W1 binding rows and N=4/6 W1/W2 rows.
- `docs/testing.md` publishes the target acceptance matrix and the
  S-wave-only L=1 reference policy (O42) is documented in forces/manual/
  solver.

### Response-SVM driver integration (P8b-2)

- `PerturbativeSector.h/.cpp`: added
  `solvePerturbativeSystemWithResponse(system, response, responseKets)`
  (validates response size and reuses the same radii/charge/proton
  pipeline as `solvePerturbativeSystem`); `solvePerturbativeSystem` is the
  wrapper with `system.response`.
- CLI `--response-svm` / job key `response_svm` in the perturbative path
  builds each trap system, runs `selectResponseSvm(system, {})`, solves
  with the selected response, and writes the selected response dimension
  in the CSV/record. CSV header is now 47 columns (27 at R49, plus the
  R58 placement/table columns and the six O44 force-set provenance
  columns).
  Records add `response_svm=on|off`; selected runs also add per-trap
  lists `response_svm_status=h0:status,...`,
  `response_svm_kets=h0:n,...` and `response_svm_candidates=h0:m,...`;
  a zero-ket selection with a nonzero source is an error. The selector
  runs with `compareWithFull=false` (no hidden full solve).
- CLI `gausscode svm` (P8a-2/3) remains the reference-state fixture path;
  response SVM is an option of the perturbative inventory run.
- Tests: `TestCli` adds a perturbative SU4 run with `--response-svm`
  (`E2 -0.970023 MeV`, columns 25/26 status/kets, record fields); all
  existing P6c-3 CSV checks updated to 27 columns; `TestResponseSvm`
  checks `solvePerturbativeSystemWithResponse` E2/radii equal the full
  driver.

### Response-state SVM (P8b-1)

- `ResponseSvm.h/.cpp`: `ResponseSvmOptions` (max selected kets,
  gain/pivot tolerances, reference-excited inclusion, opt-in
  `compareWithFull`), `ResponseSvmResult` (status, selected indices,
  response matrix, distinct-candidate rejected count, initial/final/
  full E2Iter, `minPivot`, selected gains),
  `responseCandidatesFromBlocks(system, includeReferenceSectorExcited)`
  and `selectResponseSvm(system, options, candidates)`
  (CG_FewBody [eq:svm-response-gain]).
- Candidate pool: the orthonormal retained response basis
  ([eq:response-reduction]). Block 0 projects out `system.reference` with
  two reorthogonalization passes and drops residual norms not above
  `ptOptions.overlapTolerance`; L=2 blocks contribute standard retained
  coordinates. Caller-supplied candidates are validated unit,
  mutually orthogonal and orthogonal to the reference.
- Scoring: `A = c^T (H0-E0) c`, `s_a = c . W1_a|0>`; the rank-one gain
  `(u-b^T A^{-1}s)^2 / (a-b^T A^{-1}b)` is evaluated with an incremental
  Cholesky factor `A_S = L L^T` (O(M k^2) per sweep). With several
  sources the selection score is the sum of per-source gains, so every
  component converges, not only a cancelling total; the selected-space
  component sum is checked against direct minimization at every accept
  (`F_new - F_old = -gain`). The final `finalE2Iter` is the combined
  source functional `-s^T A^{-1}s` with cross terms. Pivots not above
  `pivotTolerance` are skipped; `minPivot` reports the smallest accepted
  Schur complement. `fullE2Iter` is computed only with
  `compareWithFull=true` (off by default so the CLI pays no hidden full
  solve).
- Status: exhausting the finite pool to within `gainTolerance` (with at
  least one ket selected) is `Converged`; no admissible candidate at the
  first sweep is `Stagnated`; a `maxKets` cutoff is `BudgetExhausted`.
  `rejected = M - accepted` counts distinct unselected candidates.
- `TestResponseSvm` (33rd default test, ~0.4 s): triton spin-local P6
  tensor benchmark; 87 orthonormal response candidates (reference-sector +
  L=2 blocks) with all-pairs orthonormality, block-0 exclusion and
  non-orthogonal-candidate rejection; 5-ket selection yields E2
  -0.461647408 MeV matching `perturbSecondOrder` and `sum(gains) = -E2`;
  unconstrained selection converges with 28 kets, `minPivot > 0`,
  `Converged` status and reproduces the full driver E2Iter -1.132973563
  MeV; two-source split (0.6 s + delta / 0.4 s - delta) agrees with the
  full driver `sourceSplit` to 1.4e-16 relative.

### Spin-local/explicit SVM and trapped native families (P8a-3)

- `Svm::explicitReferenceSvm`: for A=3,4 spin-local X/R basis and explicit
  (S,T) L=0 reference sectors, evaluates each candidate shape in the full
  accepted basis with `explicitSectorStates`, accepts only strictly
  lowering candidates, records accepted labels/energies, supports
  checkpoint/restart and the same Converged/Stagnated/BudgetExhausted
  statuses. The CLI `svm` command uses `trialShapes` candidate batches for
  spin-local fixtures, writes a schema-v4 fixture with the sector line,
  and records `generator_family=trial` and `sector=...`.
- `BasisGen` trapped families:
  - `clusterBasis(alpha, hGrid, pc)`: A=5 block-diagonal
    `diag(B_alpha, h/K)` shapes with directions along x4;
  - `clusterPairSources`: local width shift `(4/R^2) n n^T` or separable
    spectator Schur complement `B' = S B S + phi n n^T - mixed mixed^T/
    (n^T B n + phi)` with `mixed = S B n`, and shifted direction
    `S d - (d.n) mixed/(n^T B n + phi)` (legacy/derivation-consistent);
  - `alphaSubset(pool, force, count, hSamples, tol, pc)`: deterministic
    greedy variational alpha selection over the h samples;
  - `clusterCore`: compact alpha pool (optionally appended trap widths)
    reduced to `coreShapes` by `alphaSubset`;
  - `a6Basis(alphaCore, traps, relativeWidths, compactShapes, seed, force,
    pc)`: A=6 [42] trap oscillator seeds, alpha-core and two relative-width
    cluster products, four compact correlated families; SPD-checked.
- CLI `basis` accepts `n-alpha` and `a6` with `--alpha-shapes`,
  `--core-shapes`, `--relative-widths`, positive `--traps`, and writes the
  `alpha_shapes`/`alpha_widths`/`alpha_directions` fixture block required
  by the cluster solvers. n-alpha uses the legacy construction (cluster
  products over the relative grid + pair-deformed sources + compact A=5
  shapes; defaults alpha 16, core 6, relative 8; `--shapes` is the compact
  count) and channel `both`; a6 uses `clusterCore` + `a6Basis` and channel
  `0+ [42]`.
- Tests: `TestBasisGen` pins cluster products, both pair-source branches
  and the a6 deterministic shapes against legacy values, checks
  alphaSubset/core/a6 counts+SPD, and solves generated n-alpha/a6 fixtures
  through the CLI; `TestSvm` spin-local explicit-sector SVM matches
  `explicitSectorStates` and CLI spin-local `svm` lowers the explicit
  energy, writes the sector/generator record and `generator_family=trial`.

### Reference-state SVM (P8a-2)

- `Svm.h/.cpp`: `SvmOptions` (max shapes, batch hint, max batches,
  stagnation window, energy/residual/overlap tolerances, trap, seed,
  checkpoint path/resume, constants), `SvmResult` (`SvmStatus`
  Converged/Stagnated/BudgetExhausted, basis, map, retained H0, energies,
  accepted/rejected counts, accepted labels/energies, `spanChanges`),
  `SpatialCandidateRows` (`concatBasis`, `spatialCandidateRows`), and
  `referenceSvm(particles, force, initial, generator, options)`.
- Candidate rows are extracted from `spatialMatrices`/`spatialOperators`
  on the accepted+candidate union (including optional `force.terms` via
  `multiForceMatrices`; NN tables are rejected until a later split). The
  exact score solves the extended generalized eigenproblem
  `[[I,v],[v^T,s]]` with `[[H_ret,w],[w^T,h_gg]]`; dependent candidates
  (residual <= tolerance) are rejected. Each winner is rechecked in the
  full accepted basis: a candidate is accepted only if the full energy
  drops by `energyTolerance`; a relative overlap cutoff that rotates the
  prior retained subspace is counted in `spanChanges` and the candidate is
  accepted only on the rechecked full-space energy drop; other
  below-tolerance candidates are rescored in the same batch while
  dependent candidates are dropped once. `rejected` counts distinct
  rejected candidates. Checkpoint v2 records the options hash (particles,
  force, seed, trap, tolerances, constants, sector), code commit, shapes,
  widths, directions, energy, batch count, accepted/rejected/span counts,
  accepted labels and energies; resume validates the options hash and
  recomputed energy, restores counters and history, handles an
  already-complete budget and warns on commit drift, so a resumed run
  matches the uninterrupted result fields. R286 adds the
  `cluster_pair=image-v1` convention token to the A=5/6 options hash so
  pre-fix spin-dependent cluster checkpoints are rejected.
  `retainedSpanContained` uses matrix products O(n^2 r).
- CLI `gausscode svm <deuteron|triton|alpha> --basis FILE --out FILE
  [--shapes N] [--batch B] [--seed N] [--tolerance T] [--max-batches N]
  [--candidates FILE [--native-stream]] [--checkpoint PATH] [--resume]
  [--record PATH]` generates native compact candidate batches beyond the
  initial fixture, writes a schema-v4 fixture with
  `generator=native-svm-v1`, the input's force/kernel_force/channel/terms/
  floor/perm_weights, accepted shapes, a fresh `basis_hash` and a
  version/commit comment; optional `--candidates FILE` (plain widths file
  or fixture) screens a designed pool in batches and stops after it unless
  `--native-stream` continues the family stream. The one-line
  `record: mode=svm ... status=... shapes=... rank=... accepted=...
  rejected=... batches=... span_changes=... initial_energy=...
  final_energy=... candidate_pool=... native_stream=... observable_tolerance=
  ... observable_converged=... matter_radius_fm=... target_level=...
  subspace_energy=... [seed_repeats=... seed_spread=...] code_version=...
  code_commit=...` record is written on request. `--level K` selects the
  excited-state subspace objective (sum of the lowest K+1 eigenvalues).
- `TestSvm`: candidate rows vs full union (0.0 diffs), A=3 full-pool SVM
  equals full `solveNucleus` energy/rank, A=4 cutoff-span rejection gives
  2 accepted, partial-budget status, duplicate residual rejection and
  stagnation batches, checkpoint/restart parity (basis, counters, labels,
  energies, status) and options-mismatch rejection, repeat determinism,
  SU(4) 3NF term SVM vs direct solve, CLI fixture/record/checkpoint smoke,
  term/channel/force preservation and re-solve to final_energy, seed-0
  continuation, designed-candidate pools (accepted, duplicate rejected,
  `--native-stream` continuation).

- Table-H0 reference SVM (P6d-2, R59):
  `buildReferenceSpace(spec)` (`PerturbativeSector`) is the shared retained
  L=0 reference builder (spin-local force, separable H0 or designated H0
  table, with the table/separable/constants checks).
  `Svm::explicitReferenceSvm(spec, initial, generator, options)` evaluates
  each candidate as a full reference-space rebuild through
  `buildReferenceSpace` (Stage A H0 = H0 table S-wave pair operator);
  `SvmOptions` trap, overlap tolerance and physConst control the build on
  the spec overloads as on the non-table path. The
  R62 Stage B branch uses `buildReferenceGroup` and the coupled reference
  objective with separate L=2 shapes (see the Stage B R62 section); the
  checkpoint options hash includes the Stage B flag and table content key,
  and stores the L=2 basis. CLI
  `gausscode svm triton|alpha --basis FILE --inventory FILE --out FILE`
  uses a table-driven inventory's H0 table as H0, swaps the fixture
  Gaussian force for the zero-strength spin-local basis force, writes a
  fixture carrying that kernel force and records
  `h0=table h0_table_sha256=... nn_parameters_h0=... pieces=...
  consumed_blocks=... ignored_blocks=... l2_shapes=0` (Stage A) or the
  v5 L=2 basis fields and `tensor_mode=iterated` with `--iterate-tensor`
  (Stage B); a v5 input fixture preserves its L=2 basis in a Stage A
  output fixture. `--nn-table` is rejected with `--inventory`, and
  non-table-driven inventories are rejected; non-zero ignored H0-table
  blocks warn. Gates in `TestSvm`: monotone table-H0 SVM against fixed
  `explicitSectorStates` and the PT driver reference E0, checkpoint
  restore parity, table-change options-hash rejection, and the CLI
  table-H0 run (record/fixture/zero kernel force/determinism, `--nn-table`
  and SU(4) inventory rejections). R62b adds the Stage B shape budget
  (`maxShapes` caps both bases), the optional L=2 candidate generator
  (`--candidates` v5 `l2Basis`), `basis_hash` output/input record fields
  and fixture-read hash validation; R63 adds spatial `svm --nn-table`
  below.

### Native basis generation (P8a-1)

- `BasisGen.h/.cpp` provides deterministic native basis generation without
  Python: `seedFrequency(A, ell, force, pc)` minimizes the spherical
  Gaussian energy on a log grid and bounded golden section (exact A=2-4,
  documented A=5 configuration estimates; matches legacy values to
  ~2.4e-7 relative); `compactBasis(A, count, seed, force, pc)` builds the
  A=2..6 SU(4) reference/isotropic seeds, the eight prescribed pair
  deformations and splitmix64 pair-weight/compact families (prescribed
  seeds are always emitted; `Basis.shapes` reports the actual emitted
  length and larger requests extend the sequence without changing earlier
  shapes); `trialShapes(A, force, count, seed, pc)` builds spin-local
  A=3,4 X/R families (reference, eight isotropic scales, 24 pair-deformed
  shapes, Halton low-discrepancy families) with exact requested count.
  Generated widths are SPD-checked. A=2-4 prescribed compact shapes and
  the 33 prescribed trial shapes match the legacy construction (to the
  seed-frequency precision); the A=5 width-derivative offsets use the raw
  Jacobi row (0.8x the legacy normalized offsets) and the A=5 sampled core
  uses an elementwise spectator scaling (documented deviations). Streams
  are native, not bit-identical NumPy/SciPy copies; committed fixtures
  remain the reference-row control.
- CLI `gausscode basis <deuteron|triton|alpha|n-alpha|a6> --out FILE
  [--kind separable|local|spin-local] [--family compact|trial]
  [--shapes N] [--seed N] [--range FM] [--strength MEV]
  [--spin-strength MEV] [--alpha-shapes N] [--core-shapes N]
  [--relative-widths N] [--traps MW ...] [--levels N]
  [--overlap-tolerance T] [--add-shapes FILE [--add-directions FILE]]`
  writes a schema-v4 fixture with `generator=native-basisgen-v1`,
  `generator_family`, 64-bit `generator_seed` (presence flag; seed 0
  honoured), `generator_requested`, `basis_hash` and a version/commit
  comment; the normal solver commands consume it and copy those fields
  into the run record. `--family trial` requires spin-local; spin-local
  requires the trial family; `--add-shapes` appends validated designed
  widths to a generated family. Trapped generation is described in P8a-3.
- Shape input and provenance (R51a-2): `gausscode basis import <system>
  --out FILE --widths FILE [--directions FILE] [--alpha-widths FILE]
  [--kind ...] [--sector ...] [--traps ...]` reads plain numeric widths
  (one shape per line or flat), validates finiteness, symmetry and SPD
  naming the shape index, and writes `generator=native-import-v1` with a
  fresh legacy-convention `basis_hash` (SHA-256 of widths then directions
  as little-endian f8). Units are fm^-2 for SU(4) paths and dimensionless
  X/R for spin-local sectors; L>0 sectors need nonzero directions; n-alpha
  and a6 take the alpha block via `--alpha-widths`.
- Code provenance: `cmake/Version.cmake` stamps the CMake project version
  and short git commit (`-dirty` when tracked files or the index differ,
  `unknown` without git) into a generated header at build time;
  `gausscode --version` prints it; run and SVM records end with
  `code_version=... code_commit=...`; written fixtures carry a
  `# gausscode <version> commit <commit>` comment; checkpoints carry a
  `code_commit` line (resume warns on drift).
- `TestBasisGen`: seedFrequency legacy references (12 cases), compact
  family counts/SPD/determinism/nested extension/A=5 36-shape extension,
  trial shape/SPD/determinism/seed dependence, legacy pins for cluster
  products/both pair-source branches/a6 shapes, generated n-alpha/a6
  fixtures solved through the CLI, CLI `basis`/`import`/`--add-shapes`/
  sector/alpha-width checks, 64-bit and zero seeds, `--version`, fixture
  version comment and `basis_hash`, invalid option rejections.
- Module map / where rows: `BasisGen.*`, `Version.h/.cpp`, `Fixture.*`,
  `app/GausscodeCgv1.cpp` (legacy CLI), `TestBasisGen`.

### Table-driven H0 and W1/W2 groups (P6d-2, R58)

- `PerturbativeSectorSpec::tables` (`shared_ptr<const TablePotentialSet>`)
  switches the explicit-sector driver to the designated H0/W1/W2
  tables: `force` must be the zero-strength spin-local basis-scale force,
  `separableH0` must be unset, and the run `PhysConst` (hbarC, massN) must
  match the table headers (1e-10 relative). `sectorSpecFromInventory`
  implements the table-driven branch (H0 table + optional Scalar3NF H0
  matched against `spec.force.terms`; coexisting OPE/DerivativeContact/
  FittedShift terms keep their mapping into `spec.w1`/`spec.w2`).
- H0: `ExplicitSpin::explicitSectorStates(..., TablePotentialSet&, ...)`
  adds the H0 table's S-wave pair operator to the spin-local primitive H0
  on the physical widths B/R^2: `momentumExplicitPairOperator` for the
  L=0 reference (1S0 s=0,t=1 and 3S1 s=1,t=0) and
  `momentumExplicitQuadraticPairOperator` (l=0 only) for the L=2 response
  blocks.
- W1/W2 groups: `buildPerturbativeSystem` appends one source per non-empty
  table block, `<label>:1S0`, `:3S1`, `:SD`, `:DS`, `:D3D1` (one tensor
  kernel per block; `tables->w1`/`tables->w2` are the incremental
  perturbation pieces, already W1-H0 / W2-W1 differences for
  cumulative sets). In Stage A the H0 tensor blocks are perturbative W1
  sources (`tensorMode = "perturbative"` when any table tensor block is
  nonzero; `dWaveProbability = 0`, `referenceBlocks = 1`); the D3D1 l=2
  diagonal and iterated tensor belong to Stage B (R60-R62, see below).
  W2 tensor terms stay
  deferred to third order (`w2DeferredTerms` counts them). The per-source
  direct W2 expectation is recorded as `w2SourceNames`/`w2DirectSplit`.
- Outputs/CLI: `--pt-report PATH` (job key `pt_report`) writes the plain
  text report (table provenance and per-block max |V| coverage,
  H0/W1/W2 definitions, per-trap cumulative H0/W1/W2 energies, radii, E1 and W2
  direct splits, the full E2 iterated T_ab matrix, diagnostics).
  `--iterate-tensor` (job key `iterate_tensor`/`stage_b`) selects Stage B
  (table-driven only); a schema-v5 fixture supplies the separate L=2
  basis but does not switch the mode implicitly. Record and report add
  `l2_shapes` and `l2_reference_blocks` (and `tensor_mode=iterated`,
  `d_wave_probability`, `reference_blocks`).
  Table-driven runs replace the fixture Gaussian force by the
  zero-strength basis force (as PPI-inspired) and record `pieces=`,
  `tensor_mode=`, `d_wave_probability=`, `nn_tables=h0:...,w1:...,
  w2:...`, `nn_parameters=...`, `consumed_blocks=`, `ignored_blocks=`
  and `reference_blocks=`. Ignored non-zero table blocks warn on stderr;
  `--nn-require-coverage` (`nn_require_coverage=yes`) fails the run.
- Gates in `TestPerturbativeLevels` (R58): explicit-sector table H0 parity
  with the spin-local `--nn-table` path (A=3 (1/2,1/2), A=4 (0,0)) and the
  SU(4) path (symmetric table); L=2 diagonal parity against the manual
  quadratic operator; table-group driver parity against manual central and
  per-block tensor groups (E0/E1/E2Direct/E2Iter), per-block source names
  and W2 splits; `sectorSpecFromInventory` table-driven branch with a
  coexisting derivative contact, Scalar3NF validation and rejections
  (separableH0, non-zero force, physconst mismatch); fdv2 anchor on the
  169-shape systematic basis with the 48-node pionlessG_600 H0 table:
  explicit -28.533746 vs spin-local -28.533764 vs fdv2 -28.585001 MeV
  (51 keV below the 0.1 MeV gate; the 510-shape benchmark reaches
  -28.584572 MeV, 0.43 keV above fdv2, documented only).
- Committed fixtures: `pionlessG_600_{h0,w1,w2}.txt` (24 nodes) and
  `pionlessG_600_h0_48.txt` (48 nodes); 48 vs 60 nodes agree to 0.8 eV
  whereas the 24-node export is 7.5 keV too bound for the H0 triton
  binding. The explicit-sector table H0 path also supersedes the earlier
  `--nn-table` L=0 spin-local table parity tests in scope.

### L=2 diagonal D3D1 kernel (P6d-2, R60)

- `ExplicitMomentum::momentumExplicitQuadraticPairOperator(particles,
  basis, space, table, terms, component = 0)` now accepts `l = 2`
  terms in addition to the S-wave `l = 0` blocks. An `l = 2` term must be
  the diagonal 3D1 channel `(s,j,t) = (1,1,0)` (D3D1); other
  l = 2 quantum numbers and l other than 0/2 are rejected. The l = 2
  orbital-spin kernel is the full `M^{D3D1}_{m_s'm_s}` of note
  [eq:quadratic-d3d1-spin] contracted with the Wick polynomial of
  [eq:quadratic-d3d1-kernel]; the double angular average is reduced by
  single-sphere Gaunt projections of the 18 monomials
  `(1, n_a, n_a n_b, z, z n_a, z^2)` and modified spherical Bessel
  functions `i_L`, `L <= 6`, as in [eq:quadratic-d3d1-bessel]
  (`D3D1OrbitalCache`). The cache is built once per solid-harmonic
  component `c = 0..4`; component 0 (`Y_20`) is axisymmetric about z so
  only diagonal pair spin transitions `m_s' = m_s` contribute, while
  other components retain all nine transitions. l = 2 terms are combined
  linearly with l = 0 pair-projector terms.
- Implementation details: the Wick polynomial is expanded in the 18
  monomials and contracted with the 3/9 spin-transition blocks
  `|1 m_s'><1 m_s| P^{t=0}` times the signed permutation action. The
  spatial kernel keeps the physical widths `B`/`B/R^2`, shape
  normalizations and permutation/pair sum of the l = 0 path; the l = 2
  kernel does not add the `(2l+1)` scalar-block factor (the spin-angular
  CG sum already accounts for the magnetic components).
- Checks in `TestExplicitMomentum` (R60):
  `A=2` D3D1 product-state diagonal vs `pairOrbitalOperators` l=2 with
  exact factors `1/10` (`M_S = +-1`) and `4/10` (`M_S = 0`), for positive
  and negative direction scales; spin trace over the three pair-spin
  states equals `3/5` of the radial block for every solid-harmonic
  component `c = 0..4` (component-trace invariance to 7e-15); Hermiticity,
  global-direction scaling invariance, `M_T` independence and l=0+l=2
  additivity for A=3,4; validation/rejection of non-D3D1 l=2 terms and
  non-0/2 l; and a direct double-sphere angular quadrature reference on a
  one-shape A=3 fully spin-polarized `S=3/2,T=1/2` basis (8x16
  Gauss-Legendre x uniform-phi nodes, no Bessel/Gaunt tables) matching to
  1.2e-14. R60 also fixes a negative-m phase bug in the l > 2 spherical
  harmonic helper of `ExplicitTensor.cpp`/`TestExplicitTensor.cpp`
  (generic P/F/G angular reference now 1.9e-15).
- R61 consumes this l = 2 D3D1 kernel in the Stage B coupled reference
  space; R62 adds production rows and the final note/docs.

### Stage B R61a: cross-channel D3D1 and J-coupled L=2 sectors

- `ExplicitMomentum::momentumExplicitQuadraticD3D1Primitive` returns the
  rectangular complex primitive matrix (rows `braSpace.dim * braBasis.shapes`,
  cols `ketSpace.dim * ketBasis.shapes`) between arbitrary bra/ket
  solid-harmonic components and spin-isospin spaces for `l=2` D3D1 terms.
  The bra/ket quadratic Wick polynomial uses independent `w_bra`/`w_ket`
  and the bilinear cross term `-4 cov V_i^T (w_bra w_ket) V_j +
  2 cov^2 tr(w_bra w_ket)`; the universal 35-monomial (degree <= 4)
  single-sphere Gaunt cache is independent of the weights, and cross-space
  pair spin transitions `|1 m_s'><1 m_s| P^{t=0}` are constructed directly
  on the product word bases. All terms must be the D3D1 channel; strengths
  combine linearly. The existing same-component/same-space R60 function is
  unchanged.
- `L2Coupled.h/.cpp` provides the Stage B total-J-coupled L=2 basis for the
  maximal partner spin `S'=A/2` (triton and alpha): product channels
  `(M',c)` in ascending `M'`/component order, the complex solid-harmonic
  overlaps `R(c,m)=<Y_{2m}|Z_c>`, the stored-basis phase convention
  `s_c=i` for components 2,4, and the complex unitary transforms
  `U^{J'M_J}_{cM'}` of note [eq:l2-coupled-transform]. The transform
  builder throws for non-maximal `S'`, whose spin magnetic sectors have
  additional internal multiplicity not covered by the scalar-isospin
  product-channel basis.
- Checks in `TestExplicitMomentum` (R61a): same-component/space cross
  kernel matches R60; A=2 full 15-channel complex product matrix equals
  the CG/solid-harmonic factor times the radial DWave block (rel 1.8e-16)
  with Hermiticity and an independent double-sphere angular quadrature
  (1.1e-16); J-coupled transform unitarity and selection (J=1 factor 1,
  other J' and off-diagonal < 2e-16); triton/alpha transform multiplicities
  and rejection of non-maximal spin.
- Checks in `TestPerturbation` (R61a): test-only A=2 coupled reference
  group in the radial state basis assembled from the explicit kernels
  (scalar `s3s1`, complex D3D1 transformed by `U`, and phased explicit
  tensor `SD`/`DS` transitions) agrees with direct
  `pairOrbitalOperators` 3S1-3D1 for H0 and a W1 tensor piece (potential
  rel 9.2e-16, W1 7.3e-17, eigen 5.7e-14, PT 3.4e-18). The cross block
  carries the expected -1 sign of the quadratic primitive relative to the
  radial L=2 state (`S H S` with S=-1 on L=2).
### Stage B R61b: coupled reference driver

- `PerturbativeSectorSpec::iterateTensor` (default `false`) selects Stage B
  and requires `tables`; non-table-driven Stage B is rejected. Stage A and
  the legacy/explicit-sector paths are unchanged when the flag is false.
- `buildReferenceGroup(spec)` (and the internal builder shared with
  `buildPerturbativeSystem`) builds the coupled reference group: the L=0
  reference block plus the maximal-spin (`S'=A/2`) J-coupled L=2 blocks at
  fixed `M_J=M_S` (4 blocks for triton, 5 for alpha). The L=2 diagonal H0
  is `T + V_S^(L=2) + V_D3D1^(L=2)` with the R61a coupled D3D1 retained
  matrix; the L=0<->L=2 H0 tensor `W_T(SD/DS)` couples only the `J'=J_ref`
  sector through the stored phased `ExplicitTensor` kernel and
  `l2ComponentPhase`. The full dense `space.h0` is diagonalized once;
  reference is its lowest nondegenerate eigenvector, response is the
  remaining eigenvectors, `dWaveProbability` is the L=2 weight and
  `referenceBlocks = 1 + n_J` (5 triton, 6 alpha). `ReferenceGroup` returns
  the ground energy, dense gap `values[1]-values[0]`, space, reference and
  response.
- `ExplicitMomentum::momentumExplicitQuadraticD3D1WeightedPrimitive`
  generalizes the R61a cross kernel to arbitrary complex symmetric 3x3
  quadratic weights. The bilinear Wick polynomial is pre-contracted into
  14 fixed structure polynomials against the universal monomial cache, so
  each radial grid point is a 14-term contraction. The Stage B driver uses
  this with complex spherical-harmonic weights
  `sum_c R(c,m) w_c`/`sum_c conj(R(c,m)) w_c` for each pair of spin
  magnetic projections and the CG factors of each `J'` transform; the
  result equals the direct product-channel `U^dagger O U` contraction.
- W1/W2 are assembled as dense retained operators (`DenseSourceTerm` +
  `buildSources(space, state, denseTerms)`): l=0 pair terms on the L=0
  block and every L=2 coupled block through
  `momentumExplicitQuadraticPairOperator`; SD/DS tensor terms between
  L=0 and the `J_ref` L=2 block; D3D1 terms on every L=2 block through
  the R61a/R61b coupled kernel. Table W1/W2 start at the W1/W2
  differences (the H0 tensor is in H0). W2 tensor terms are no longer
  deferred (`w2DeferredTerms = 0`) and `w2Direct = <0|W2|0>` includes the
  D-wave admixture and SD/DS cross terms; source names and W2 direct
  splits follow the Stage A naming.
- Radii use block-local insertion matrices (`rhoBlocks`, `protonBlocks`)
  on every reference block: L=0 `rho`/`proton` plus L=2 sector
  `rho`/`proton` contracts canonicalized with the L=2 map; the matter,
  point-proton and charge radii sum the block contributions of the full
  reference and `psi1`. Legacy `rhoRetained`/`protonRetained` stay the
  block-0 matrices.
- `certifyDenseGroundState(space, reference)` checks stationarity,
  lowest eigenvalue and nondegeneracy of the full dense H0 and returns
  `values[1]-values[0]`; `certifyGroundState` dispatches to it whenever
  H0 has off-block entries, and `solvePerturbativeSystem` reports the
  dense certificate as `certifiedGap` for coupled systems.
  `responseCandidatesFromBlocks` orthogonalizes every block's candidates
  against the reference and previously accepted candidates (disjoint
  Stage A blocks are unchanged), so `selectResponseSvm` and
  `selectResponseShapes` work on Stage B systems.
- Outputs carry `tensorMode = "iterated"`, `referenceBlocks = 1 + n_J` and
  the L=2 reference weight in the existing CSV/report/record fields.
- Checks: `TestExplicitMomentum` R61b weighted bilinearity (1.2e-16) and
  factorized J-coupled A=2 contraction (3.6e-16); `TestPerturbativeLevels`
  T5 zero-tensor reduction (triton/alpha E0/E1/E2 and radii; E0 diff
  5e-15/5e-14, E1/E2 < 3e-16, D-wave weight 0, `referenceBlocks`
  5/6); triton tensor coupled ground state (`dWaveProbability` 2.96e-4,
  certified gap 9.171174 MeV, W1/W2 D3D1 sources, source reciprocity,
  radii from `rhoBlocks`, lambda finite differences/Taylor scan, response
  SVM to full E2Iter and response-shape SVM); alpha tensor coupled ground
  state (6 blocks, `r_pp = r_m`, certified gap 10.057181 MeV). Legacy
  SU(4)/PPI/R58/R59 rows are unchanged.

### Stage B R62: L=2 reference SVM, fixture v5 and production CLI

- Fixture schema v6 (`Fixture.h/.cpp`) adds optional `l1_shapes`,
  `l1_widths` and `l1_directions` for a separate L=1 linear basis
  (nonzero directions required, widths finite SPD); schema v5/v6 readers
  accept both L=2 and L=1 blocks, and `fixtureBasisHash` appends the L=1
  widths/directions after the L=2 block so legacy v3/v4/v5 hashes are
  unchanged. `basis import` accepts `--l1-widths/--l1-directions`, and
  SVM output fixtures preserve an input v6 L=1 basis; table-driven SVM/PT
  records report `l1_shapes` when present.
- Fixture schema v5 (`Fixture.h/.cpp`) adds optional `l2_shapes`,
  `l2_widths` and `l2_directions` for a separate L=2 quadratic basis
  (nonzero global vectors required; L=2 widths checked finite, symmetric
  positive definite). Absent blocks fall back to `basis2 = basis.widths +
  basis.directions` (legacy). `fixtureBasisHash(basis, l2)` appends the L=2
  widths then directions to the v3/v4 hash; `basis import` accepts
  `--l2-widths FILE --l2-directions FILE` (spin-local triton/alpha only,
  both required), and `writeFixtureFile` writes schema v5 when an L=2
  basis is present. Explicit L=1/L=2 sector solves (`triton`/`alpha`
  `--sector`) select the v6 `l1Basis` / v5 `l2Basis` when present; v3/v4
  fixtures use the primary block. Existing v3/v4 fixtures and hashes are
  unchanged.
- `Svm::explicitReferenceSvm(spec, initial, generator, options)` with
  `spec.iterateTensor = true` runs the Stage B coupled reference SVM:
  each candidate shape is appended to both the L=0 basis and spec.basis2
  (its direction when nonzero, otherwise a deterministic fallback from
  the geometry pair/Jacobi directions), evaluated with
  `buildReferenceGroup`, and accepted by the coupled ground-state (or
  `targetLevel` subspace) objective. `SvmResult` carries the final
  `l2Basis`, `l2Rank`, D-wave probabilities and reference block count;
  SVM checkpoints store the L=2 basis and include the Stage B flag in the
  options hash. CLI `svm --inventory --iterate-tensor` writes a v5
  fixture and records `l2_shapes`, `l2_rank`, `tensor_mode=iterated`,
  `d_wave_probability` and `reference_blocks`; `SvmOptions` trap,
  overlap tolerance and physConst control the reference build on the spec
  overloads as on the non-table path.
- CLI: `--iterate-tensor` (job key `iterate_tensor`/`stage_b`) selects
  Stage B for perturbative runs (requires `--inventory`; non-table-driven
  inventories rejected; non-perturbative commands reject the flag).
  A v5 fixture supplies the separate L=2 basis for both Stage A response
  channels and Stage B, but does not switch the mode implicitly; the
  SVM output fixture preserves the input v5 L=2 basis in Stage A. Stage B
  reports `tensor_mode=iterated`,
  `d_wave_probability`, `reference_blocks`, `l2_shapes` and
  `l2_reference_blocks` in the CSV/report/record. `estimatePerturbativeMemory`
  takes an optional `iterateTensor` flag covering the coupled reference
  group's dense operators and J' blocks.
- Gates: `TestBasisGen` v5 import/hash/rejections; `TestSvm` Stage B
  coupled reference SVM, fallback directions, fixed-basis parity,
  checkpoint restore and table-change rejection; `TestCli` R62 production
  rows: triton mmwly_600 v5 import -> Stage B reference SVM -> PT with
  response SVM (`tensor_mode=iterated`, nonzero D-wave weight, 5 blocks),
  triton/alpha pionlessG_600 (zero-tensor reduction, 5/6 blocks, `w2DeferredTerms=0`),
  alpha mmwly_600 D3D1 row in the heavy gate, and the pionlessG_600
  24/48-node grid-sensitivity comparison; `TestPerturbativeLevels`
  checks the enlarged Stage B memory estimate and R61b coupled gates.
- R62b (O41 low findings): `SvmOptions.maxShapes` caps both the L=0 and
  L=2 bases (initial L=2 above the cap throws; `--shapes` default includes
  the initial L=2 count); `explicitReferenceSvm` gains a 5-argument
  overload taking an optional L=2 candidate generator, used by CLI
  `svm --candidates` on v5 fixtures (matched shape counts, separate L=2
  widths/directions, fallback when empty); `l2CoupledTransforms` rejects
  `twoMJ`/`twoSp` parity mismatch; Stage B sets
  `PerturbativeSystem::referenceBlock = -1` for the coupled reference;
  the zero-tensor Stage B path checks the L=0-lowest assumption
  (`dWaveProbability > 1e-10` throws); `readFixture` validates a present
  `basis_hash` and SVM records report the output fixture `basis_hash`
  plus `input_basis_hash`; non-perturbative `--iterate-tensor` is
  rejected.

### SU(4) spatial SVM with NN tables (R63/R296b)

- `Svm.cpp::assembleSpatialPrimitive` adds the optional momentum-space NN
  table contribution through `su4TablePotential` (the SU(4) L=0 3S1 S-S
  block), matching `Solver.cpp buildProblem`; the P-wave channel rejects a
  table. `SvmOptions::tableForce` is the carrier; spin-local A=5,6
  cluster and L=0/L=2 reference SVM paths pass the same table through
  `SolveExtras` to `clusterSpinReferenceStates`/
  `clusterOrbitalReferenceStates`. `svmOptionsHash` includes the table
  content digest so a table change invalidates checkpoints.
- CLI `svm <system> --basis FILE --nn-table FILE --out FILE` accepts an
  SU(4) separable/local fixture (not spin-local, not with `--inventory`,
  `--iterate-tensor`, or `--channel P`), loads the table into
  `SvmOptions::tableForce` via `TableForce`/`loadTableForce` and records
  `h0=nn_table`, `nn_table_sha256`, `nn_preset`,
  `nn_parameters`, `nn_consumed_blocks=3S1` and `nn_ignored_blocks`
  (nonzero ignored blocks warn). The output fixture does not embed the
  table; pass `--nn-table` again to re-solve it.
- Gates: `TestSvm` spatial NN SVM reproduces the plain separable SVM
  energy, matches the direct solve on the final basis, lowers the energy
  monotonically and rejects a table-changed checkpoint; `TestCli` checks
  the CLI record/fixture and rejection combinations plus the
  `--iterate-tensor` non-perturbative error.

### Table-free Interaction and SolveExtras seam (R296a/R296b/R297)

- Core `Interaction` no longer carries NN tables (`nn`/`nnTable` removed;
  `Interaction.h` no longer includes `Momentum.h`). `Solver.h` exposes
  `SolveExtras` with `extraPotentials[L]` pointers (L=0/1),
  `clusterOrbitalPotential` for the coupled A=5,6 block layout and
  `alphaGroundsOverride`; core solver/assembly functions consume these
  generic primitive matrices without referencing `NNTable` or
  `TableForce`.
- Extended `TableForce` (`inc-extended/gausscode/extended/TableForce.h`,
  `TableForce.cpp`) provides the single-table handle, a deterministic
  content digest and a path/file-digest cached loader; `TableSolver`
  (`inc-extended/gausscode/extended/TableSolver.h`, `TableSolver.cpp`)
  composes the table kernels into `SolveExtras` matrices for direct
  SU(4)/spin-local/cluster/cluster-orbital/explicit-sector solves and
  table-aware alpha grounds. `SvmOptions::tableForce` replaces the old
  `force.nn`/`force.nnTable` SVM carrier.
- Direct/legacy paths (`GausscodeMain`/`GausscodeDirectHandler`) load
  `TableForce` and pass `SolveExtras`; perturbative paths use
  `spec.tables`/`tableW1` only (no `spec.force.nn` fallback). The legacy
  `--nn-table` CLI behavior, table digests/checkpoint hashes, display
  `+nn` labels and record provenance are preserved.
- R297 completes the physical isolation: `Momentum`, `TablePotential`,
  `EftOperators`, `ExplicitMomentum`, `ExplicitTensor` and `DWave`
  headers, together with the SVM headers `Svm.h`, `ResponseSvm.h`,
  `SvmSpec.h`, `ResponseSvmSpec.h` and the legacy-driver headers
  (`GausscodeInternal.h`, `OperatorInventory.h`, `PerturbativeSector.h`,
  `ForceSetMaterialize.h`, `PpiProduction.h`, `SvmCli.h`,
  `GausscodeMain.h`), moved to `legacy/cpp/inc/gausscode/` (stable
  extended headers remain under `cpp/inc-extended/gausscode/`), and the
  table/EFT sources plus `TablePotential.cpp` moved from
  core/legacy_core into `gausscode_extended`. Table kernels were
  extracted from the mixed core files into `SpinLocalTable.cpp`,
  `ClusterSpinTable.cpp` and `ExplicitSpinTable.cpp` with declarations
  in `inc-extended/gausscode/extended/TableKernels.h` and
  `ExplicitSpinTable.h`. Core `ExplicitSpin.h`, `ClusterSpin.h` and
  `SpinLocal.h` are analytic-only; `Solver.cpp` has no table includes or
  branches, directly or transitively. Baseline `SolveExtras` uses a
  dedicated `clusterOrbitalPotential` field rather than overloading the
  orbital-L array, and the memory preflight accepts an explicit extra-
  operator count (S and P table matrices on the `both` channel are
  counted separately). `explicitReferenceSvm` rejects `tableForce` on
  the A=3/4 explicit path (the CLI already rejected that combination).
  Table/EFT tests moved out of the default CTest surface into the
  extended suite (registered when `GAUSSCODE_BUILD_EXTENDED_PHYSICS=ON`);
  `TestPerturbation` and `TestTaylor` split their core analytic cases
  (default) from their table/EFT cases (extended compile definition).
  `TestDefaultIsolation` verifies the default source and public header
  sets and the `gausscode`/`gausscode-expert` binaries carry no
  table/EFT/SVM headers or symbols. The extended API/include-root contract
  is documented in `legacy/cpp/extended/README.md`; `TestExtendedBackend` was its
  non-legacy contract consumer. `TestCluster` adds a SU(4)
  `n-alpha`/`a6` CLI `--nn-table` parity case through
  `GausscodeDirectHandler`.

### Stage C table/response support (R64a-R70; O40/O42 closed)

- `Sector.h/.cpp` adds `pairSpinTransition` / `spinIsospinPairSpinTransition`
  for the general pair spin-isospin transition `|s ms'><s ms| P^t_{ij}`
  (s = 0/1, t = 0/1, same-space and cross-space).
- R64c adds the L=1 linear global-vector primitive foundation:
  `Orbital.h/.cpp` linear overlap/kinetic/rho/line-rho moments with the
  3/(4pi) harmonic normalization and `ExplicitSpin` orbitalL=1 coordinate
  matrices (`l1ShapeNormalization`, direction scaling cancels in the
  normalized matrices).
- R64d completes the L=1 diagonal sector path: `ExplicitTensor.cpp` adds
  `explicitPairWavePrimitiveLinearLinear` for general pair partial-wave
  blocks between linear primitives (A=2 3P0 calibration to 1/6 of the
  coupled radial block and a direct A=3 sphere quadrature check of the
  S-wave spectator contraction), and `ExplicitMomentum.cpp` adds
  `momentumExplicitLinearPairOperator` for H0 S-wave l=0 table blocks.
  `explicitSectorStates(..., orbitalL=1)` now consumes the H0 table H0,
  matching T + the linear pair operator in the retained coordinates.
- `ExplicitTensor.cpp` adds `explicitPairWavePrimitiveQuadratic`, a general
  scalar L=0 -> quadratic L=2 pair partial-wave transition for arbitrary
  `(lp,l,s,j,t)` blocks using the pair-frame quadratic source polynomial,
  general pair spin transitions and the existing Gaunt/modified-Bessel
  angular cache. A=2 SD calibration matches `pairOrbitalOperators` to
  1e-11 relative (`TestExplicitMomentum`).
- R64e generalizes table coverage and Stage A response sources to all
  remaining table blocks: named 3P0, every valid generic `pw:` block
  (P/F/G diagonal and coupled off-diagonal channels) and spin-independent
  `scalar:<l>` blocks (decomposed into the antisymmetry-allowed s=0,j=l
  and s=1,j=l-1,l,l+1 pair-wave terms). Coverage now reports all blocks
  of the channel-complete `ope_600_all` fixture as consumed.
- `PerturbativeSector` recognizes diagonal D-wave `pw:2,2,...` blocks
  (1D2 `pw:2,2,0,2,1`; 3D2 `pw:2,2,1,2,0`; 3D3 `pw:2,2,1,3,0`) in table
  coverage and appends them as Stage A W1 response sources using the
  shared L=2 response channels; W2 D-wave blocks are deferred by rank
  selection.
- R64f lifts the Stage B rejection of pair-wave terms: W1/W2
  `pairWaveTerms` are projected onto the `J_ref` coupled L=2 block with
  `coupledPairWaveCrossRetained` (using the same product-channel
  transform and stored component phase as the tensor cross terms) and
  added as dense symmetric L=0<->L=2 cross blocks. `w2DeferredTerms`
  stays zero and `TestPerturbativeLevels` T6c checks Stage B P/F/scalar
  pair-wave sources. (R72/O43 also adds the L=2(J') diagonal block matrices
  for all coupled transforms through the quadratic-quadratic kernel.)
- R66 makes H0 generic Stage C blocks (3P0, generic `pw:` and
  `scalar:<l>`) consistent across Stage A and Stage B: they are appended
  to W1 in both paths (Stage B keeps only the named H0 SD/DS/D3D1 tensor
  in H0), so coverage and actual consumption agree. The new pair-wave
  kernels now reject mismatched spin-isospin spaces.
- R70 closes O42 by documenting the L=1 reference H0 limitation:
  `explicitSectorStates(..., orbitalL=1)` consumes only the H0 S-wave
  blocks (1S0, 3S1); spin-dependent P-wave H0 blocks would require a
  total-J/component-aware sector API and remain unsupported.
  `tableCoverage(table, orbitalL)` defaults to 0 (full Stage C coverage,
  unchanged); `orbitalL=1` reports SD/DS/D3D1/3P0/`scalar:<l>`/`pw:` as
  ignored, and `svm --inventory --l1-reference` uses it so non-zero
  ignored blocks warn and appear in `ignored_blocks`. The rule is
  documented in `TablePotential.h`, `README.md` and this section.
- R71 post-R70 audit (R64a-R70):
  `explicitPairWavePrimitiveQuadratic` now retains the complex angular
  coefficient until the L=2 component phase (i for c=2,4) is applied;
  components c=2,4 were previously identically zero (direct quadrature
  now covers all five quadratic and all three linear components).
  Explicit-sector CLI solves select the separate v6 `l1Basis` (and v5
  `l2Basis`) when present; `SvmOptions::referenceOrbitalL != 0` is
  rejected on spatial SVM paths; explicit L=1 references validate finite
  directions and width-only candidates receive deterministic nonzero
  directions; the disk table cache (`loadTableForce`) is covered for
  file invalidation. `ExplicitSpin` L=1/L=2 normalization rejects non-finite
  directions; Stage B pair-wave coupling is checked to reproduce Stage A
  in the zero-tensor limit and A=4 L=1 many-body projectors match the
  independent `directElement` reference. R72 resolves the remaining O43
  quadratic-quadratic pair-wave/Stage B diagonal limitation.
- R72 completes O43: `explicitPairWavePrimitiveQuadraticQuadratic`
  implements the general quadratic-quadratic pair-wave transition for
  arbitrary `(lp,l,s,j,t)` and complex Cartesian weights (generalized
  monomial projection cache and CG/spin transitions); Stage B
  `coupledPairWaveRetained` adds diagonal L=2(J') block matrices for all
  coupled transforms, so W1/W2 pair-wave terms act on L=2-admixed
  references. The table loader (`loadTableForce`) caches disk tables by
  content digest, catching same-size/timestamp rewrites. Gates: D3D1 primitive match for A=3/4
  (A=4 aliasing/regression check with the quadrature-scale tolerance),
  direct quadrature for A=2, independent quadratic-quadratic double-sphere
  quadrature for A=2/3/4, Stage B W2 `scalar:0` diagonal expectation
  (nonzero on a tensor-admixed reference, zero on pure L=0), and CLI v5
  `l2Basis` L=2 solve parity.
- R73 post-R72 audit hardening: the direct double-sphere quadrature
  helpers share the production Wick/Gaunt reduction, so
  `TestExplicitMomentum` adds an independent position-space separable
  reference (9D Gaussian-times-polynomial primitive/form-factor integral
  via Gauss-Hermite quadrature with conditional role covariance) for the
  scalar->quadratic and quadratic-quadratic kernels (A=3: SD/DS, 3P0/3P1/
  3P2, 3D2, 3P2-3F2, 3D3-3G3, 1P1 zero, D3D1 and both DS orientations),
  matching to 1e-9 relative or better. Rotational-consistency gates for
  the R72 kernel at A=3/4 check Hermiticity, reality after J-coupling,
  M_J independence and J-block diagonality (off-diagonal channels need
  both orientations). The vacuous A=4 tolerance is tightened to
  `1e-8 * scale`, A=2 uses a relative tolerance, and the A=4 D3D1 match
  is labelled aliasing/regression. `coupledPairWaveRetained` guards the
  real-part projection with an imaginary-part residual check;
  `TestSvm` restores disk-vs-in-memory NN-table parity. The triplet
  `lp=l` nonzero scalar->quadratic matrix element is legitimate rank-2
  spin-orbital coupling, not a bug; `ExplicitTensor.h` and
  `docs/forces.md` state the selection rules explicitly.
- R69 adds independent A=3 double-sphere quadrature checks for the
  general quadratic and linear-linear pair-wave kernels on diagonal/
  off-diagonal P/F pair channels (`TestExplicitMomentum`; R71 extends
  them to all five quadratic and three linear components, 1e-14/1e-13
  agreement).
- R68 completes L=1 separable/many-body support: `SeparableSetup` and
  `separablePairSpatial`/`separableSubsetSpatial` handle linear
  primitives (l1 shape normalization, directed frame algebra and the
  linear Wick element), and `explicitSectorManyBodyMatrix` validates
  against an independent `Projector::directElement` linear reference.
  The spatial SVM path caches disk-backed table loads by path and file
  digest (`loadTableForce`), invalidating same-size/mtime rewrites.
- R225 corrects the L=1 separable pair/subset harmonic factor:
  `separablePairSpatial` and `separableSubsetSpatial` now multiply the
  linear Wick element by 3/(4 pi), matching the normalized-linear
  convention of `Orbital.cpp` [eq:linear]. The missing factor had made
  the separable pair and many-body matrix elements 4 pi/3 too large;
  `TestExplicitSector` adds independent `directElement` pair and
  many-body linear references at that convention.
- R270 corrects the explicit A=3/4 L=1 linear-primitive table kernel
  `explicitPairWavePrimitiveLinearLinear`: the Gaussian moment of two
  linear factors needs `2(mean products)+contraction`, and the
  normalized-linear harmonic factor is `3/(4 pi)` rather than
  `3/(2 pi)`. `TestExplicitMomentum` adds independent A=3/4
  analytic-vs-table L=1 parity checks (physical widths `B/R_ref^2`,
  matched `separableTable`) and updates the direct-quadrature helpers;
  the analytic trapped-3n benchmark path is unchanged.
- R271 adds an independent position-space Gauss-Hermite reference for
  linear-linear pair-wave kernels (including lp=1,l=3 P/F in the quartet
  spin sector), marks the direct-quadrature helpers as consistency
  checks, and pins an end-to-end table-driven A=3 L=1 H0/W1 anchor in
  `TestPerturbativeLevels`.
- R67 consumes fixture v6 `l1Basis` in a separate odd-parity L=1
  reference SVM path: `SvmOptions::referenceOrbitalL=1`,
  `buildReferenceSpace(spec, orbitalL)`, non-table explicit L=1
  `explicitReferenceSvm`, and CLI `svm --l1-reference` (v6 fixture
  required; records `reference_orbital_l=1`, `l1_shapes`, `l1_rank`;
  output preserves the L0 basis and writes the final L=1 basis under
  v6). `solveExplicitSector` now accepts L=1 spin-local sectors. The L=1
  reference H0 is S-wave-only (1S0, 3S1); P-wave H0 blocks are explicitly
  unsupported and reported as ignored by R70 coverage. Stage A response
  remains L=2-only.

### Perturbative CLI, CSV and run record (P6c-3)

- `OperatorInventory::readOperatorInventory(path)` reads the text
  inventory format documented in `OperatorInventory.h`:
  `gausscode operator inventory v1` header; one
  `prescription = su4-study|ppi-inspired|table-driven` line; an optional
  `pieces = incremental|cumulative` line (table-driven only); one `term`
  line per operator with whitespace-separated `key=value` fields (`label`,
  `kind`, `channel`, `placement=auto|H0|W1|W2`, `fitted`,
  `strength`, `range_fm`, `kappa_fm2`, `regulator`, `source`, `shifts`,
  `table`). Kind names are the enum names (or lowercase kebab aliases);
  table paths are resolved relative to the inventory file and loaded with
  `readNNTable` (an `NNTablePotential` term supplies the designated
  whole potential table at its placement); duplicate fields, unknown keys
  and malformed values throw; the reader applies placement defaults,
  validates
  the inventory and, for table-driven inventories, validates the
  designated table set. `OrderingSummary` / `orderingSummary` expose the
  canonical record fields separately (`prescription`, `iterated`, `w1`, `w2`,
  `fourNf`, `iteration`) for the run record and CSV; `str()` returns the
  semicolon-separated canonical line (`orderingRecord` uses it) and
  `compact()` the token-safe no-space form for the record's `ordering=`
  field.
- CLI: `--inventory FILE` (job key `inventory`) selects the
  explicit-sector perturbation driver on `triton`/`alpha`. The fixture
  supplies the spin-local X/R basis, its `directions` block (L=2) and an
  explicit L=0 sector via `--sector` or the fixture `sector` line;
  `--levels` must be 1; `--nn-table` and the Lanczos eigensolver are
  rejected; every trap in `--omega0` (or fixture traps) produces one row.
  For SU(4)-study the fixture spin-local force strength/range and terms
  must match the inventory; for PPI-inspired and table-driven inventories
  the CLI builds the zero-strength spin-local basis-scale force from the
  fixture range and its many-body terms, taking the NN force from the
  separable `NNSinglet`/`NNTriplet` terms or the designated tables. The
  table-driven mode also accepts `--pt-report PATH` (job key `pt_report`)
  and strict coverage `--nn-require-coverage` (job key
  `nn_require_coverage`); ignored non-zero blocks warn otherwise.
  `sectorSpecFromInventory` errors (malformed OPE/contact channels,
  table-less terms, H0 many-body mismatches) remain fatal; R97/R100
  map `3P0` contacts/OPE to L=1 pair-wave sources. Reduced-solver
  flags/job keys: `--pt-solver dense|cg` (`pt_solver`), `--pt-cg-tol T`
  (`pt_cg_tol`), and `--pt-cg-max-iterations N` (`pt_cg_max_iterations`);
  the driver overlap tolerance is also the perturbation
  `ptOptions.overlapTolerance`.
- CSV (`Csv.h/.cpp`): `PerturbativeRow`, `perturbativeCsvHeader()` and
  `writePerturbativeLevels()` write 47 CRLF columns (41 legacy plus the
  six force-set provenance columns); the two-runner writer enables the
  optional trailing `reference_level` column (48 columns, R301) while
  the default/legacy layout remains 47 columns:
  `system,channel,h0_mev,index,shapes,reference_rank,total_rank,
  response_dimension,e0_mev,e1_mev,e2_direct_mev,e2_iter_mev,e2_mev,
  cumulative_mev,matter_radius_fm,delta_matter_radius_fm,
  point_proton_radius_fm,delta_point_proton_radius_fm,charge_radius_fm,
  delta_charge_radius_fm,has_w2,w2_deferred_terms,prescription,four_nf,
  iteration,response_svm,response_svm_kets,e_h0_mev,e_w1_mev,
  e_w2_mev,delta_e_w1_mev,delta_e_w2_mev,d_wave_probability,
  tensor_mode,pieces,h0_table_sha256,w1_table_sha256,w2_table_sha256,
  consumed_blocks,ignored_blocks,reference_blocks`. Optional proton/
  charge fields are empty when the sector has no physical proton content;
  energies are separate through E2. `e_h0/e_w1/e_w2` are the cumulative
  energies E0, E0+E1 and E0+E1+E2 (the deltas are E1 and E2); text fields
  with commas (block lists) are double-quoted, and table fields are empty
  for non-table prescriptions.
- Run record: `mode=perturbative inventory_sha256=<sha256 of the
  inventory file> prescription=... iterated=... w1=... w2=... 4nf=...
  iteration=... ordering=<OrderingSummary::compact()>
  inventory_tables=<label:sha256,...> inventory_tables_sha256=<hash>
  pt_solver=... pt_cg_tol=... pt_cg_max_iterations=...` plus the standard
  basis/force hashes, traps, levels, sector, tolerance, constants, memory
  limit, job source and status. `ordering=` is the full canonical record
  string in token-safe form (semicolon separators, no spaces);
  `inventory_tables` lists every attached NN table for legacy
  prescriptions with its SHA-256 (`none` when absent); force-set
  inventories include only the designated `NNTablePotential` terms
  (Set 1: `table-w1:<sha>`, no H0/contact entries; Set 0/2: `none`), and
  `inventory_tables_sha256` hashes that manifest, so a changed table
  changes the record. Set-1 `--pt-report` prints the `table W1`
  provenance with mode-specific per-block coverage. The separate
  ordering fields identify every iterated H0 term and the 4NF placement
  directly; an
  iterated 4NF appears in `iterated=` and `4nf=H0`, while a W2 term makes
  `iteration=W1+W2`. Table-driven runs append `pieces=`,
  `tensor_mode=`, `d_wave_probability=`, `nn_tables=h0:<sha>,w1:<sha>,
  w2:<sha>`, `nn_parameters=h0:<digest>,...`, `consumed_blocks=`,
  `ignored_blocks=` and `reference_blocks=`.
- `TestCli` P6c-3 coverage (temporary fixtures/inventories/tables,
  cleaned up): SU4-study inventory through a job file (`pt_solver=cg`,
  `pt_cg_tol=1e-11`, `pt_cg_max_iterations=200`) reproduces the triton
  pins (-5.137711/3.577105/-0.970023 MeV and radii) and alpha pins
  (-16.611703/7.177907/-2.150025 MeV and radii) with all 47 columns and
  record ordering fields (including `ordering=`); explicit W2 placement
  of `c2s` gives
  `W1+W2`, `has_w2=true` and `e2 = e2_direct + e2_iter`; PPI-inspired
  inventory (separable H0 -17/-9 MeV, 3NF -5 MeV, iterated 4NF, W1 OPE +
  contacts + singlet shift, fixture spin-local strength ignored for PPI)
  reproduces the R42 triton pins (-1.498567/5.599964/-1.606509 MeV,
  r_m 1.86052 +0.019945, r_pp 1.93765 +0.025285, r_ch 2.06483 +0.023727
  fm) and PPI record (`iterated=3nf,4nf,nn-singlet-h0,
  nn-triplet-h0`, `4nf=H0`, W1 six terms); error paths cover
  non-L=0/missing sectors, wrong system, levels > 1, `--nn-table` with
  `--inventory`, and malformed inventory text. R58 adds the table-driven
  pionlessG_600 run (47 columns, record and `--pt-report` fields, ignored
  fixture force, constants mismatch rejection, and coverage warning vs
  `--nn-require-coverage` failure on a table with a non-zero scalar
  block).

### Radii

- \(r_{\rm pp}\): proton coordinates relative to the CM
  ([eq:point-proton]); \(r_{\rm m}=\sqrt{\langle\rho^2\rangle/A}\).
  \(r_{\rm pp}=r_{\rm m}\) for the deuteron, spatially symmetric SU(4)
  states and the \(T=0\) alpha.
- \(r_{\rm ch}\) adds \(R_p\), \((N/Z)\langle R_n^2\rangle\) and the
  Darwin–Foldy term ([eq:charge]); one-body operator only; the
  spin–orbit radius term vanishes in the \(L=0\) spaces.
  `Observables.h` implements the one-body conversion.

## 3. Module map (`cpp/` and `legacy/cpp/`)

| header / source | contents |
|---|---|
| `inc/gausscode/PhysConst.h`, `src/PhysConst.cpp` | constants, derived K, validation, dump |
| `inc/gausscode/BasisGen.h`, `src/BasisGen.cpp` | P8a native basis generation: seed frequencies, compact SU(4) and spin-local trial families |
| `inc-extended/gausscode/Svm.h`, `src/Svm.cpp` | P8a-2/P8a-3 reference SVM: candidate rows, extended generalized-eigenvalue scoring, nested/full-energy acceptance, explicit spin-local SVM, checkpoint/restart, CLI support |
| `inc-extended/gausscode/ResponseSvm.h`, `src/ResponseSvm.cpp` | P8b-1 response SVM: candidate blocks, Hylleraas functional, exact gain formula, nested greedy selection |
| `legacy/cpp/inc/gausscode/SvmSpec.h`, `legacy/cpp/inc/gausscode/ResponseSvmSpec.h`, `legacy/cpp/src/SvmSpec.cpp`, `legacy/cpp/src/ResponseShapeSvm.cpp` | legacy SVM spec adapters: table-driven H0/Stage-B reference and response-shape entry points |
| `inc/gausscode/JobFile.h`, `src/JobFile.cpp` | fdv2-style job parser, CLI overrides, `physConstFromJob` |
| `inc/gausscode/Cli.h`, `src/Cli.cpp`, `JobSchema.h/.cpp`, `FixtureIo.h/.cpp` | `gausscode_cli` shared library (R227): shared scalar parsers, cgv2 job-key metadata seed, per-front-end key policies and fixture/basis I/O (`FixtureSpec`/`writeFixtureFile`, widths/directions readers) |
| `src/BasisCli.cpp`, `legacy/cpp/src/SvmCli.cpp`, `legacy/cpp/src/GausscodeMain.cpp`, `legacy/cpp/src/GausscodeDirectHandler.cpp`, `legacy/cpp/src/GausscodeLegacyHandler.cpp`, `legacy/cpp/inc/gausscode/GausscodeInternal.h` | `gausscode_apps` library (R228-R232): basis/SVM entry points, facade dispatch, split direct-Hamiltonian and legacy-perturbative handlers |
| `app/Gausscode.cpp`, `app/GausscodeExpert.cpp` | default two-runner CLIs (R292; high-level Set-0 core and explicit analytic/basis) |
| `legacy/cpp/app/GausscodeCgv1.cpp`, `legacy/cpp/app/GausscodeCgv2.cpp` | opt-in legacy cgv1 facade (`build/legacy/gausscode`) and cgv2 force-set CLI (`build/cgv2/gausscode-cgv2`); require `GAUSSCODE_BUILD_LEGACY_CLI=ON` |
| `inc/gausscode/Geometry.h`, `src/Geometry.cpp` | Jacobi transform, pairs, pair frames |
| `inc/gausscode/Basis.h` | widths/directions arrays, particles/dim/shapes |
| `inc/gausscode/Angular.h`, `src/Angular.cpp` | pair channels `(l,s,j,t)`, validation, CG/recoupling |
| `inc/gausscode/Sector.h`, `src/Sector.cpp` | total `J/parity/T` sectors and explicit spin-isospin bases |
| `inc/gausscode/Blocks.h`, `src/Blocks.cpp` | rectangular `block`/`apply` retained-space API, `transposedPrimitiveApply` |
| `inc/gausscode/Interaction.h`, `src/Interaction.cpp` | force defaults/overrides, `ForceTerm`, optional separable pair (table-free since R296b) |
| `inc/gausscode/Symmetry.h`, `src/Symmetry.cpp` | spatial weights, permutation transforms, ket lists/valence reduction |
| `inc/gausscode/Internal.h`, `src/Internal.cpp` | spin/isospin algebra and permutation actions |
| `inc/gausscode/SpinLocal.h`, `src/SpinLocal.cpp` | spin-local matrices and closed-form inverse |
| `inc/gausscode/Kernel.h`, `src/Kernel.cpp` | typed `Slots` view over `GaussianKernel.cpp` |
| `src/GaussianKernel.cpp` | shared C++17 kernel: `extern "C" make_matrices`, 8 slots, d=1..5 |
| `inc/gausscode/MetricMap.h`, `src/MetricMap.cpp` | canonical orthogonalization, retention/floor, `MetricMap` |
| `inc/gausscode/Projector.h`, `src/Projector.cpp` | many-body subset frames, projected subset algebra, reduced overlaps |
| `inc/gausscode/MultiForce.h`, `src/MultiForce.cpp` | many-body separable projector slots and contraction |
| `inc-extended/gausscode/Momentum.h`, `src/Momentum.cpp` | extended: spectral kernel, grids/Bessel, NN table I/O/contractions |
| `inc-extended/gausscode/DWave.h`, `src/DWave.cpp` | extended: A=2 radial orbital Gaussians, D/P-wave NN blocks, two-channel solve |
| `inc-extended/gausscode/EftOperators.h`, `src/EftOperators.cpp` | extended: P5-1 pair-level EFT operators: derivative contacts, static OPE partial waves, leg regulator |
| `inc-extended/gausscode/ExplicitMomentum.h`, `src/ExplicitMomentum.cpp` | extended: P5-2 explicit-sector L=0 momentum pair operators: pair spin-isospin projectors, normalized spectral kernel, Blocks adapter |
| `inc/gausscode/Orbital.h`, `src/Orbital.cpp` | L=2 quadratic global-vector Wick moments: overlap/kinetic/rho/pair and transition kernels |
| `inc/gausscode/Cluster.h`, `src/Cluster.cpp`, `src/ClusterSpin.cpp` | explicit A=5,6 cluster internal states, permutation overlaps/weights, cluster pair spin-isospin blocks, spin-local/quadratic cluster matrices, sector partners |
| `inc/gausscode/ExplicitSpin.h`, `src/ExplicitSpin.cpp`, `inc-extended/gausscode/extended/ExplicitSpinTable.h`, `src/ExplicitSpinTable.cpp` | analytic A=3,4 L=0/L=1/L=2 S,T sector matrices, retained states, spin-isospin blocks and rectangular L=0<->L=2 transition; extended table-driven H0 overload |
| `inc-extended/gausscode/ExplicitTensor.h`, `src/ExplicitTensor.cpp` | extended: P5-3b L=0<->L=2 spin rank-2 tensor transitions: source-J elimination, Gaunt angular factors, real phased blocks |
| `inc-extended/gausscode/extended/TableKernels.h`, `src/SpinLocalTable.cpp`, `src/ClusterSpinTable.cpp` | extended: spin-local/cluster momentum-space NNTable pair-wave kernels extracted from the core analytic files |
| `inc/gausscode/Perturbation.h`, `src/Perturbation.cpp` | P6a/P6b perturbation core: response reduction, dense and CG retained solves, source builder/cache, diagnostics, +/-lambda model, complex Taylor samples |
| `inc/gausscode/Taylor.h`, `src/Taylor.cpp` | R38 numerical Taylor expansion engine: Cauchy-circle DFT projection, M ladder, radius scan |
| `legacy/cpp/inc/gausscode/PerturbativeSector.h`, `legacy/cpp/src/PerturbativeSector.cpp` | P6c-1/P6d-2 explicit-sector perturbation driver: operator groups, table-driven H0/W1/W2 groups, shared rank-2 L=2 channel blocks, W2 deferral, first-order radii and corrections |
| `legacy/cpp/inc/gausscode/OperatorInventory.h`, `legacy/cpp/src/OperatorInventory.cpp` | P6c-2a/P6c-3 operator inventory: ordering defaults/validation, ordering summary/record, inventory text reader, C0/projector conversions, driver spec translation, table-driven set collection |
| `inc-extended/gausscode/TablePotential.h`, `src/TablePotential.cpp` | extended: P6d-1/P6d-2 designated H0/W1/W2 table set: consistency validation, cumulative differences, block coverage, content digest |
| `inc-extended/gausscode/extended/TableForce.h`, `src/TableForce.cpp` | extended `TableForce` handle, content digest, path/file-digest table loader |
| `inc-extended/gausscode/extended/TableSolver.h`, `src/TableSolver.cpp` | extended table-potential assembly (`su4TablePotential`, `spinLocalTablePotential`, cluster/orbital/explicit-sector and alpha-ground helpers) feeding `SolveExtras` |
| `inc/gausscode/Solver.h`, `src/Solver.cpp` | problem assembly, solve paths, dense/Lanczos, validation, timings |
| `inc/gausscode/Memory.h`, `src/Memory.cpp` | checked size products, memory estimates/preflight |
| `inc/gausscode/Fixture.h`, `src/Fixture.cpp` | fixture schema v3/v4 read/check (v4 optional sector and generator provenance), expected rows, basis hash |
| `inc/gausscode/Hash.h`, `src/Hash.cpp` | SHA-256 strings/files |
| `inc/gausscode/Csv.h`, `src/Csv.cpp` | level CSV and P6c-3 perturbative CSV formatting (CRLF) |
| `inc/gausscode/Observables.h` | one-body charge radius conversion |
| `legacy/cpp/app/GausscodeCgv1.cpp` | opt-in legacy cgv1 CLI parsing/flags/job mode, perturbative inventory dispatch, record/CSV/profile (requires `GAUSSCODE_BUILD_LEGACY_CLI=ON`) |
| `tools/ExportNN.cpp` | standalone fdv2/nn2b table exporter (built with fdv2 compiler) |

The kernel source moved to the new tree at `cpp/src/GaussianKernel.cpp`;
its two callers are `gausscode::runKernel` and the legacy Python
`backend.py` (in-tree reference; see `kernels.md` and [eq:scalar] through
[eq:two-body-kernels]).

## 4. Calculation pipeline

1. **Entry and inputs (legacy cgv1 CLI; opt-in legacy build).**
   `GausscodeCgv1.cpp` reads CLI flags or a job file
   (`JobFile::loadCli`), resolves the fixture (`readFixture`, schema v3/v4),
   force overrides and `PhysConst` (job > fixture > default), checks
   memory (`estimateMemory`/`enforceMemoryBudget`) and validates options.
2. **Operator assembly.** SU(4): `buildProblem` builds `spatialMatrices`,
   restores units (`spatialOperators`), adds the pair potential and any
   many-body `multiForceMatrices` terms, and the P4a
   `momentumPairOperator` table contribution. Spin-local:
   `spinProblem` uses `buildSpinMatrices`, the central/spin combination,
   `momentumSpinLocalPotential` and the triton proton insertion.
3. **Canonical space.** `canonicalize` validates a finite nonnegative
   diagonal floor and drops near-null diagonals, scales
   the overlap to unit diagonal and keeps overlap eigenvalues above
   `overlap_tolerance * max`; it returns the map \(C\) with \(C^TNC=I\)
   for retained states ([eq:canonical-transform], [eq:ritz]).
4. **Solve.** Dense path uses `dsyevr` subset LAPACK on the retained
   Hamiltonian; the iterative path is thick-restart Lanczos with double
   reorthogonalization and dense fallback. The solver returns retained
   levels, residuals, primitive coefficients `c = C z`, radii and timings.
5. **System wrappers and output.** `solveNucleus` (A=2..4), `solveNalpha`
   (with trapped alpha reference and S/P channels), `solveA6` ([42]
   sector) and `solveClusterOrbital` (A=5,6 dense D/SD orbital cluster
   channels) fill `LevelRow`s; `writeLevels` writes the CSV and the run
   record carries basis/force hashes, traps, constants, solver settings,
   NN provenance and status. With `--inventory` (job key `inventory`) the
   triton/alpha path reads the operator inventory, builds
   `PerturbativeSectorSpec` through `sectorSpecFromInventory`, solves
   `buildPerturbativeSystem`/`solvePerturbativeSystem` per trap, writes
   `PerturbativeRow`s through `writePerturbativeLevels` and records the
   `mode=perturbative` ordering fields.

## 5. Basis and fixtures

Native basis construction lives in `BasisGen.h/.cpp` (P8a-1/P8a-3):
`seedFrequency`, `compactBasis`, `trialShapes`, and trapped-channel
families (`clusterBasis`, `clusterPairSources`, `alphaSubset`,
`clusterCore`, `a6Basis`); `Svm.h/.cpp` adds `spatialCandidateRows`,
the reference SVM and `Version.h/.cpp` the build-time code stamp.
`gausscode basis` writes native fixtures with `native-basisgen-v1`
provenance; `gausscode basis import` writes designed widths as
`native-import-v1`; `svm` writes `native-svm-v1`; all carry a version/
commit comment and `basis_hash`, readable through the same fixture
schema. The solver also replays fixture v3/v4
written by `legacy/scripts/export_basis.py` (header fields
`system`, `A`, `channel`, `force`, `kernel_force`, `physconst`,
`overlap_tolerance`, `diagonal_floor`, `traps`, `levels`, `shapes`,
`perm_weights`, `term`, `basis_hash`, `expected`, `widths`, `directions`,
optional `checks`). Small fixtures are committed in
`cpp/tests/fixtures/`; CTest `ExportFixtures`/`ExportHeavyFixtures`
generate larger sets into the build directory when the legacy Python
dependencies are available. The legacy basis-family constructions are in
`../legacy/docs/solver.md` sec. 5 and the theory note; the committed
legacy fixtures remain the reference-row control.

## 6. Where to make a change

| area | source to start with | native validation |
|---|---|---|
| Physical constants / job parsing | `PhysConst.*`, `JobFile.*` | `TestJobFile`, `TestPhysConstFdv2` |
| Pair kernel / buffer ABI | `GaussianKernel.cpp`, `Kernel.*` | `TestKernel`, replay tests |
| Geometry / symmetry / internal algebra | `Geometry.*`, `Symmetry.*`, `Internal.*` | `TestSymmetry`, `TestSpinLocal`, `TestReplayParity` |
| Angular channels / sectors / rectangular blocks | `Angular.*`, `Sector.*`, `Blocks.*` | `TestAngular`, `TestSector`, `TestBlocks` |
| Spin-local assembly / radii | `SpinLocal.*`, `Observables.h` | `TestSpinLocal`, `TestCli` |
| Overlap map / retention / memory | `MetricMap.*`, `Memory.*` | `TestMetricMap`, `TestIterative` |
| Many-body projectors | `Projector.*`, `MultiForce.*` | `TestProjector` |
| Momentum NN adapter / tables | `Momentum.*`, `SpinLocal.*`, `Solver.*` | `TestMomentum`, `TestNNProducer`, `TestCli` |
| A=2 D/P-wave radial orbitals | `DWave.*` | `TestDWave` |
| Pair-level EFT operators (contacts, OPE) | `EftOperators.*` | `TestEftOperators`, `TestNNProducer` |
| Explicit-sector momentum pair operators (P5-2) | `ExplicitMomentum.*` | `TestExplicitMomentum` |
| Explicit A=3,4 S,T sectors (L=0/L=1/L=2) / orbital transitions | `Orbital.*`, `ExplicitSpin.*`, `Sector.*` | `TestOrbital`, `TestExplicitSector` |
| Pair spin rank-2 tensors / all-M spin-isospin spaces (P5-3a) | `Sector.*`, `ExplicitSpin.*` | `TestSpinTensor` |
| L=0<->L=2 spin rank-2 tensor transitions (P5-3b) | `ExplicitTensor.*`, `ExplicitSpin.*` | `TestExplicitTensor` |
| Perturbation theory engine (P6a/P6b) | `Perturbation.*`, `Blocks.*`, `ExplicitSpin.*` | `TestPerturbation`, `TestBlocks` |
| Numerical Taylor expansion gates (R38/R85) | `Taylor.*`, `Perturbation.*` (`retainedModelSample`, `retainedHamiltonianSample`) | `TestTaylor`, `TestPpiH0` |
| Explicit-sector perturbation driver / first-order radii (P6c-1) | `PerturbativeSector.*`, `Perturbation.*` (`firstOrderObservable`), `ExplicitSpin.*`, `ExplicitMomentum.*`, `ExplicitTensor.*` | `TestPerturbativeLevels` |
| Operator inventory and ordering prescription (P6c-2a) | `OperatorInventory.*`, `PerturbativeSector.*`, `Interaction.*` | `TestOperatorInventory` |
| Perturbative CLI / inventory reader / CSV / record (P6c-3) | `app/GausscodeCgv1.cpp`, `OperatorInventory.*`, `Csv.*` | `TestCli` |
| Native basis generation (P8a-1) | `BasisGen.*`, `Fixture.*`, `app/GausscodeCgv1.cpp` (`basis`) | `TestBasisGen` |
| Reference-state SVM (P8a-2/P8a-3/R52/R59) | `Svm.*`, `Solver.*`, `ExplicitSpin.*`, `PerturbativeSector.*`, `app/GausscodeCgv1.cpp` (`svm`; trapped A=5 S/P, A=6 [42]; table H0 via `--inventory`) | `TestSvm`, `TestProductionBasis` |
| Trapped native basis families (P8a-3) | `BasisGen.*` (`clusterBasis`/`clusterPairSources`/`alphaSubset`/`clusterCore`/`a6Basis`), `app/GausscodeCgv1.cpp` (`basis` n-alpha/a6) | `TestBasisGen` |
| Response-state SVM (P8b-1/P8b-2/R55) | `ResponseSvm.*`, `PerturbativeSector.*`, `Csv.*`, `app/GausscodeCgv1.cpp` (`--response-svm`, `--response-candidates`) | `TestResponseSvm`, `TestCli` |
| P8 production-basis hand-off (P8c) | `BasisGen.*`, `Svm.*`, `ResponseSvm.*`, `PerturbativeSector.*` | `TestProductionBasis` |
| Shape import/export and code provenance (R51a-2) | `app/GausscodeCgv1.cpp` (`basis import`, `--add-shapes`, `svm --candidates`), `Fixture.*`, `Version.*`, `cmake/Version.cmake` | `TestBasisGen`, `TestSvm` |
| A=5,6 cluster sector resolution / explicit weights / CLI sectors | `Cluster.*`, `Symmetry.*`, `Solver.*` | `TestCluster` |
| CLI / CSV / record / fixture I/O | `app/GausscodeCgv1.cpp`, `Csv.*`, `Fixture.*` | `TestCli`, `TestReplayParity` |
| Formulae / conventions | `CG_FewBody.tex` labels | all tests above |

## 7. Validation status

The committed reference rows (`examples/deuteron.csv`,
`examples/charge_radii.csv`, `examples/a6_convergence.csv`) are
reproduced by the legacy `TestCli` (all six deuteron rows, charge radii
rows, and the default/heavy a6 scan rows; opt-in legacy build since
R292). The R292 default build passes 28/28 default CTest entries plus
2/2 heavy entries; the opt-in legacy build passes its 96 non-heavy
entries. Details, fixture protocol and test-by-test coverage are in
`testing.md`.

- Native replay (P0/P1): deuteron, triton, alpha (SU(4) and spin-local,
  A=3,4), n-alpha S/P and A=6 [42] match the legacy reference rows to
  the recorded tolerances; `TestRadialReference` pins two-body levels
  to the radial equation/separable resolvent.
- P2: memory estimates and preflight, streamed retained product,
  dense/Lanczos parity, Lanczos residuals/restarts/fallback.
- P3: many-body Gaussian projectors b=2..4, reduced overlap against
  independent J_* integration, PSD, two-sided sums.
- P4b-3: explicit A=3,4 spin-isospin sector matrices for arbitrary S,T
  and L=0 or L=2 in `ExplicitSpin.h/.cpp`; the L=0 matrices match the
  legacy spin-local triton/alpha energies and point-proton radii, the
  L=2 sectors use the quadratic global-vector primitives of
  `Orbital.h/.cpp` (Wick moments, [eq:quadratic-primitive],
  [eq:wick-moment], [eq:quadratic-ops]) and the rectangular
  L=0<->L=2 transition kernel ([eq:quadratic-cross]); cross-sector
  spin-isospin blocks, optional fixture schema v4 `sector` metadata and
  CLI `--sector L,twoS,twoJ,twoT,parity` dispatch (`TestOrbital`,
  `TestExplicitSector`). The H0 spin-local matrices are J-independent
  (product of orbital and spin scalars); the full multi-M_L J-coupled
  basis and tensor spin blocks are deferred to P5.
- P4b-4: explicit A=5,6 cluster spin-isospin states (`Cluster.h/.cpp`:
  SU(4)-singlet core times valence nucleon / antisymmetric pair,
  [eq:cluster-internal]); permutation overlaps give explicit
  antisymmetrizer weights equal to the [41]/[42] weights divided by 4/9
  ([eq:cluster-weights], `TestCluster`), with identical spectrum when
  passed through `solveNalpha`/`solveA6`; partner resolution
  (`clusterSectorPartners`, `isClusterSector`) and CLI/fixture
  `--sector` labels for n-alpha (L=0 J=1/2; L=1 J=1/2,3/2) and a6
  (J=1 S=1 T=0 / J=0 S=0 T=1). `clusterPairBlocks` provides the
  explicit (1/A!)<chi_a|O_pair sgn(q)U_q|chi_b> blocks for I,
  sigma_i.sigma_j and the 1S0/3S1 pair projectors in the same permutation
  order as `spatialWeights(A)` (O30 foundation; TestCluster checks the
  identity overlap and total-S spin-spin relation). R76 adds
  `ClusterSpin.*` (`buildClusterSpinMatrices`) and wires
  `solveNalpha`/`solveA6` for a dense spin-local `V_c + V_sigma
  sigma.sigma` force on physical fm^-2 cluster widths (A=5 S channel;
  A=6 L=0; no terms/NN/perturbative yet). The A=4 alpha reference in
  `alphaGrounds` converts physical widths to X/R for the existing
  spin-local path (and uses `explicitSectorStates` for A=4 when scalar
  many-body terms or an NN table are present). R77 adds the L=0 1S0/3S1
  cluster NN-table potential (`buildClusterPairWavePotential`), scalar
  many-body terms in `clusterSpinProblem`, and the corresponding A=4
  alpha reference. R79 adds the A=5 L=1 P-channel spin-local cluster
  kernel (linear primitive Wick factors in `buildClusterSpinMatrices`,
  S/P row ordering in `solveNalpha`), and R81 adds
  `buildClusterLinearPairWavePotential` for A=5 P-channel L=0 1S0/3S1
  table blocks (linear projection cache converted to the unnormalized
  cluster convention, `invertSpdSmall`/frame helpers widened to d=4);
  R88 adds the generic linear cluster pair-wave kernel for 3P0/SD/DS/
  D3D1/pw/scalar table blocks in A=5 P; R92 adds the quadratic L=2
  cluster kernels (`buildClusterScalarQuadraticPairWavePotential`,
  `buildClusterQuadraticQuadraticPairWavePotential`) and the dense D/SD
  orbital solve (`solveClusterOrbital`, `clusterOrbitalProblem`) for A=5
  and A=6; R93 adds the SD perturbative response and R94 the L=2/SD
  reference SVM; R95 adds the PPI-inspired cluster inventory
  (`buildClusterSeparablePairPotential` L=0/L=1/L=2 analytic separable
  pair H0, separable H0 in cluster S/P/SD perturbation paths, scalar
  many-body H0 terms and FittedShift sources) and corrects the cluster
  quadratic-quadratic permutation rotation to the ketBuffers convention;
  R96 adds the cluster Stage B coupled reference group and closes O30.
- P4b-1: pair-channel validation and Clebsch-Gordan/recoupling algebra
  (`TestAngular`), explicit total `J/parity/T` sector metadata and
  spin-isospin bases (`TestSector`), and the rectangular retained
  `block`/`apply` API (`TestBlocks`).
- P4b-2: A=2 radial orbital Gaussians \(u_{B,l}(p)\) for l=0,1,2 with
  analytic overlap/kinetic/trap moments and NN table contractions
  ([eq:radial-orbital], [eq:radial-block]); 3S1-3D1 mixing, committed
  mmwly_600 W2 D blocks, and the 3P0 control (`TestDWave`, including
  the symmetric A=3,4 3P0 pair-weight vanishing check in `TestSector`).
- P4a: manufactured separable/local Gaussian tables reproduce the
  position-space pair kernels to 1e-15 (A=2, A=3 with spectators);
  scalar l-cutoff (l≤4 2e-9, l≤8 1e-14) and grid refinement (n=16→48
  1.3e-4→1.8e-15); SU(4) deuteron with a separable NN table equals the
  plain solve (−0.039735626 MeV); spin-local vs SU(4) triton matches
  for equal and spin-split blocks; `TestNNProducer` checks the
  committed `mmwly_600` H0/W1/W2 and OPE-only tables (Hermiticity,
  signed S-D reference `SD = -6.91155215` at p' = 1.948,
  p = 2.669 fm⁻¹, adjoint `DS = -6.91155215`, transposed
  `SD = -4.32683399`; regeneration to <1e-12; withheld
  interpolation point 3–6e-3; truncation rejection; the P5-1 analytic
  OPE at power 4 against the OPE-only table and at power 2 against a
  fresh `gaussian_power=2` producer table).
- P5-1: pair-level derivative contacts and static OPE in
  `EftOperators.h/.cpp` with the standard Gaussian leg regulator
  ([eq:gaussian-leg-regulator], [eq:derivative-contacts],
  [eq:sd-separable], [eq:ope-momentum]); `TestEftOperators` (closed-form
  1S0 OPE, central/tensor split, angular convergence, committed OPE-only
  table at power 4 to 3e-8, MMWLY H0 deuteron binding −2.2325 MeV,
  A=2 contacts/mixing, signed two-state PT2 interference). R28 corrected
  the producer-table conversion to `(hbar c)^3/m_N` (the committed R17
  tables were small by `(2 pi)^3/(hbar c)^3 = 30975.6`) and regenerated
  the four committed tables.
- P4a-4 (R30): channel-complete NN tables — generic `pw:` blocks and
  `channels` manifest in `NNTable` (`findBlock`), `ExportNN channels=`
  key (labels or `@gen(jmax,lmax)`; default set byte-identical to the
  committed tables), `eftOpeChannelBlocks` for arbitrary channels, new
  committed fixture `ope_600_all.txt` (fdv2 ppi family piece 1 with zero
  contacts, gaussian4, 9 channels, 18 blocks); `TestEftOperators` checks
  all blocks against the fixture (worst 2.3e-7, producer projection),
  1D quadrature central ratios, Hermiticity/symmetry 1e-14, part split
  2e-14, angular convergence; `TestNNProducer` regenerates the table
  (0 difference) and compares a fresh power-2 export with the analytic
  projection (1.4e-8); `TestMomentum` covers generic block I/O and
  rejections. Also fixed the P5-1 part split above.
- P5-3a: spin rank-2 pair tensors and all-M spaces
  ([eq:pair-tensor]); `TestSpinTensor` (all-M spaces, orthonormality and
  S^2/T^2/S_z/T_z eigenstate checks; Hermiticity/Cartesian symmetry/scalar
  `P^{s=1}-3/4`/singlet annihilation 1e-16; all-M sum rule
  `25/(32 pi) P^{s=1}` 1e-16; cross-sector Hermiticity and same-space
  consistency; triton pair strength `25/(64 pi)` for S'=3/2 and zero for
  S'=1/2 with M_S and M_T independence; alpha `25/(64 pi)` for S'=2 and
  zero for S'=0,1; pair sum annihilates the triton and alpha singlets;
  all-M L=0/L=2 sector matrices equal the highest-weight ones to 3e-15).
- P5-3b: spin rank-2 tensor / S-D transitions ([eq:tensor-transition],
  [eq:tensor-source]); `TestExplicitTensor` (A=2 reduction 1e-15,
  component diagnostics off-diagonal 6e-17, all-five component norms and
  M_S/M_T strength invariance 2e-15, position-space separable reference
  A=2/A=3 and A=4 selected q/k ~2e-11, generic single-sphere angular
  reference P/F/G with t=1 and c=0..4 ~1e-15, one-sided vs two-sided
  permutation sum, Blocks/transpose, selection rules 3P0/3P1/3D3-3G3
  nonzero, kernel basis/size/term-grid rejections, analytic P5
  triton/alpha E2 -17.611780/-31.907528 MeV with forbidden channels
  <1e-32, off-diagonal direct diagonalization lambda^2 scaling and MMWLY
  W2 smoke).
- P6a: perturbation-theory core ([eq:cg-perturbation],
  [eq:pt-expansion], [eq:pt-spectral], [eq:response-reduction],
  [eq:response-solve], [eq:pt-hylleraas],
  [eq:pt-finite-difference]); `TestPerturbation` (plan vectors with
  congruence, finite differences, response edge cases and curvature
  rejection; A=2 analytic 3S1-3D1 E2 -15.460626 MeV; A=3,4 explicit
  benchmarks: trap-only triton/alpha E2 -17.611780/-31.907528 MeV
  matching spectral sum and +/-lambda model, spin-local H0
  -18.056981/-42.352588 MeV, truncated-response monotonicity). R35
  audit fixes: response-ket normalization before the reduction (scaling
  invariance), nested-space partial sums, actual forbidden source,
  generalized response-range check, wording.
- P6b: source providers (`SourceTerm`, `buildSources`, `SourceCache`
  with state fingerprint, call counting), `transposedPrimitiveApply`,
  conjugate-gradient solve vs dense with the eta/gap bound, grouped
  source split, `trackedBlock` and the E1/W2/W1-on-psi1 path;
  `TestPerturbation` extensions (see the P6b section for numbers).
- P5-2: many-body L=0 matrix elements in the explicit (S,T) sectors
  (`ExplicitMomentum.h/.cpp`, [eq:sector-momentum],
  [eq:singlet-pair-weights]); `TestExplicitMomentum` (A=2 reduction to
  DWave 1e-15, singlet pair weights 1e-14, equal-strength SU(4)
  reduction, position-space local-Gaussian central/spin reference 2e-15,
  one-sided vs two-sided permutation sum 1e-14, Blocks adapter,
  SU(4)-path singlet-band and spin-local momentum-path energy parity
  1e-9, S-wave smoke of `mmwly_600_h0` and analytic power-2 OPE).
  P5-3c (closed-form angular factors / Schwinger construction) remains
  an optional optimization; P5-3b tensor/S-D L=0<->L=2 transitions are
  in `ExplicitTensor`.

## 8. Performance

Measured on Intel i9-9980HK (16 threads), macOS, 2026-12-19, OpenMP
kernel; see `testing.md` for the full host/settings table:

| gate / run | time / memory |
|---|---:|
| native replay deuteron / triton / alpha | 10 ms / 30 ms / 0.14 s |
| reduced n-alpha / a6 default | 1.7 s / 2.2 s |
| triton spin-local / alpha spin-local | 0.36 s / 1.1 s |
| a6 default dense Ritz (`dsyevr` subset) | 64 ms (was 2.20 s) |
| a6 default Lanczos (retuned) | 726 products, 27 restarts, 222 ms (slower than dense) |
| one b=3 many-body term on a6 default | ~8 s (was 50 s, tiled OpenMP) |
| native default CTest (30 tests with fdv2) | ~60 s |
| native replay peak RSS deuteron/triton/alpha/n-alpha/a6/spin-local | 9 / 30 / 116 / 319 / 774 / 291–425 MB |

The default a6 memory estimate is 690.5 MB against 791 MB peak RSS.
The Gaussian kernel remains the dominant cost for SU(4) assembly
(\(n^2 A! d^2\)); OpenMP is on by default on Linux and on macOS when
libomp is found; `-DGAUSSCODE_NATIVE=ON` adds `-march=native` (rounding
level changes only). Kernel blocking and the A=6 valence-exchange
reduction are described in `kernels.md`.

## 9. Decisions index (avoid relitigating)

1. A=2 keeps default `--force separable`; packaged forces are not
   deuteron-calibrated; calibration uses `--force local --range ...
   --strength ...`; no dedicated force kind.
2. Spin-local deuteron reports both `3S1` and `1S0` rows from central
   combinations on the symmetric spatial path; no explicit spin–isospin
   basis for A=2.
3. Central two-body forces only; tensor coupling/D-state/quadrupole are
   absent from the built-in Gaussian forces (P4b/P5 add orbital and EFT
   operators).
4. The kernel handles d=1 with determinant 1 and closed-form slots.
5. OpenMP defaults: Linux always; macOS when libomp or a GCC-like
   compiler is available; serial fallback; native flags stay opt-in.
6. Spin-local inverse uses closed-form 2×2/3×3 cofactors pinned against
   Cholesky/`numpy.linalg`.
7. `Level` names: `deuteron`, `triton`, `alpha`, `n-alpha`, `a6`;
   channels `0`, `3S1`, `1S0`, `S`, `P`, `0+ [42]`.
8. Overlap threshold is `overlap_tolerance` (default 1e-8); `cutoff` is
   reserved for physics. fdv2 constants and job-file format are adopted
   (R16).
9. Kernel scheduling: blocked ket-row sweeps and A=6 valence-exchange
   reduction; native flags stay opt-in.
10. P4a conventions: Y-projected kernel in MeV fm³, p in fm⁻¹, no
    `2/pi`; the 2^(3/4) leg factor belongs to primitives; NN table
    regulator is included by the producer and never reapplied; L=0
    S-wave blocks only until P4b; D-wave mixing flagged.
11. Legacy Python reference lives under `legacy/`; new development is
    in `cpp/`; `cpp/inc/gausscode/` follows fdv2's `inc/` header
    directory convention (R18).
12. P6 finite problem uses intermediate normalization and the
    response-space reduction of plan sec. 8 with dependent-direction
    removal; the dense P6a core is real-valued orthonormal retained
    algebra, the +/-lambda model carries the reference couplings (the
    response-response blocks of W1 enter at O(lambda^3)), and the
    operator inventory/ordering prescription (O33) is the P6c gate.
13. P6b: sources follow the Blocks ket-to-bra convention
    (`transposedPrimitiveApply` for the reverse orientation) and are
    cached by caller registry ID plus a state/space fingerprint; CG
    solves the whitened operator and reports the smallest Krylov Ritz
    value as an upper gap estimate; explicit-sector X/R widths convert
    to physical `B / R^2` for momentum-space pair operators.
14. R38: Taylor coefficients come from Cauchy-circle samples of the
    reference-column model Hamiltonian `H(x) = H0 + x(|0><v| + |v><0| -
    E1|0><0|) + x^2 E2d|0><0|` with `v = W1|0>`, exact through O(x^2)
    (other W1 elements enter at O(x^3), so `E(x=1)` is a model iterate);
    the branch is normalized `<0|psi(x)> = 1`; observables use the
    bilinear form without conjugation, exact for real x. The M ladder
    settles when every coefficient's rung difference is within the
    tolerance on the global scale or its roundoff floor
    `(sqrt(M) + k + 1) eps max|f|/r^k`;
    the radius scan's `c_0 = f(0)` guard and cross-radius check are
    necessary, not sufficient (poles with cancelling residues in `f/x`
    pass both; energy branches of a matrix family are algebraic, and the
    physics gates cross-validate against the direct solve). This is the
    primary E/psi/observable gate for P6c-1; central differences remain
    the coarse cross-check.
15. P6c-1: the trap-0 table uses unfitted demonstration couplings (OPE
    Lambda 600 MeV power 2; C2s = C2t = -0.5, C2SD = +0.3 MeV fm^5), W1 =
    OPE + contacts (no W2, flagged); its two-shape rows are regression
    pins, not basis-converged physics (nested 2->5 shapes change E0 by
    21% and delta r_m by x20). With the R42 physical-width tensor kernels
    the full-strength rows are weakly perturbative (|E2| ~ 0.2|E0|,
    E() series settles to radius ~0.8); the weak-W1 rows (strengths x0.1)
    demonstrate the perturbative regime (model E(1) within 0.12-0.60 keV
    of E0+E1+E2, Taylor radius 1.5). The SU(4)-study H0 is the legacy
    local force parameters in the spin-local matrices with spinMev = 0;
    radii/charge formulas follow the note and report point-proton/charge
    only for physical isospin content. All W1 tensor groups share one set
    of L=2 channel blocks; W2 tensor terms are deferred to third order
    (`w2DeferredTerms`).
16. P6c-2a: the inventory is a data model independent of the prescription;
    defaults follow plan sec. 7 (SU(4) study H0 = common NN + optional
    scalar 3NF + optional iterated model 4NF; PPI-inspired H0 = independent
    singlet/triplet separable NN + scalar 3NF, W1 = OPE, derivative
    contacts, fitted shifts, model 4NF at W1), 4NF placement configurable,
    each (kind, channel, shifts, placement) key unique (double counting
    throws), and the record lists prescription, iterated terms, W1/W2 and
    the 4NF placement with `iteration=W1+W2` or `W1-only`. C0 conventions:
    C_0^s = C_s - 3 C_t, C_0^t = C_s + C_t, C_0 = sqrt(2/pi) R^3 g in the
    Y-projected table convention (Lambda = 2/R). P6c-2b added the
    separable singlet/triplet pair path, L=2 diagonal H0 blocks and scalar
    many-body H0 sources, so the driver accepts both SU(4)-study and
    PPI-inspired inventories (matching H0 many-body terms against
    `spec.force.terms`); R85 adds perturbative Model4NF and 3NF/4NF
    FittedShift sources through `SectorOperatorGroup::manyBodyTerms`;
    R97 maps `DerivativeContact channel=3P0` to the L=1 3P0 pair-wave
    source. R100 closes O33 with the production PPIG400 fit preset,
    inventory, fixture and rows (`PpiProduction.h`); R104 adds the W1
    scalar 3NF `FittedShift` in W1 to that inventory and the target rows.
17. P6c-2b: the PPI-inspired H0 uses analytic separable singlet/triplet
    Gaussian projectors (`SeparablePairForce`, L=0 and L=2,
    [eq:quadratic-pair-element]) and scalar separable 2..4-body projectors
    from `force.terms` (L=0 and L=2; zero for body rank = A with traceless
    w). `momentumExplicitQuadraticPairOperator` implements the L=2 diagonal
    momentum-table kernel (including the w^2 Wick cross term); it agrees
    with the analytic separable matrices to ~7e-10 on a converged grid and
    the equal-strength equal-range SU(4) limit matches `solveNucleus`.
    PPI inventories map NNSinglet/NNTriplet to `separableH0`, match
    Scalar3NF/Model4NF H0 entries against `force.terms`, and map
    NNSinglet/NNTriplet FittedShifts to W1/W2 pair groups. R42 also fixed
    the tensor transition width convention: explicit tensor kernels use
    the physical B/R^2 bases in `PerturbativeSector` and the Taylor/
    perturbation tests, changing tensor E2 (e.g. triton SU4
    -54.735776 -> -0.970023 MeV; E1 and radii unchanged).
18. P6c-3: perturbative runs are selected by `--inventory FILE` (job key
    `inventory`) on triton/alpha with an explicit L=0 sector and
    `levels = 1`; the inventory file is `gausscode operator inventory v1`
    (relative table paths resolve against the inventory directory,
    ordering defaults and validation run on read). PPI runs take the X/R
    basis scale and many-body terms from the spin-local fixture and
    replace its strength/spin by the separable H0 terms; SU4 runs require
    the fixture force to match `NNCommon`. `--pt-solver dense|cg`,
    `--pt-cg-tol`, `--pt-cg-max-iterations` select the reduced solver.
    The 27-column perturbative CSV reports separate E0/E1/E2 direct/
    iterated/cumulative energies and radius corrections; the run record
    adds `mode=perturbative`, `inventory_sha256`, the table manifest
    `inventory_tables`/`inventory_tables_sha256`, `prescription`,
    `iterated`, `w1`, `w2`, `4nf`, `iteration`, the compact canonical
    `ordering=` string and reduced-solver settings so iterated terms
    (including an iterated 4NF) and table contents are identified. R85
    accepts Model4NF in W1/W2 and many-body FittedShifts; R97 maps
    `DerivativeContact channel=3P0` to the L=1 3P0 pair-wave source;
    R100 closes O33 with the production PPIG400 fit preset/inventory/
    fixture/rows (`PpiProduction.h`); R104 adds its W1 scalar 3NF
    `FittedShift` (`3nf-w1`) in W1, fitted to hold `B(3H)` at W1 on
    the declared N=80 basis, and the legacy W1 regression rows.
19. P8a-1/P8a-2: native basis streams are deterministic splitmix64/Halton
    (not NumPy/SciPy bit copies); prescribed compact seeds are always
    emitted and larger counts extend without reordering. Reference SVM
    scores candidate rows by the exact extended generalized eigenproblem,
    rejects dependent candidates, rechecks full-space energy before
    accepting (recording `spanChanges` when the relative overlap cutoff
    rotates the prior retained subspace), and checkpoints shapes/seed/batch
    state for exact restart. The spatial candidate-row API currently uses
    the union kernel and extracts new rows; it is isolated so a kernel row
    mode can replace it later.
19b. P8a-3: spin-local/explicit reference SVM uses full accepted-basis
    block evaluation (no spatial generalized-eigen shortcut because each
    shape carries the 4-component spin-isospin block); trapped native
    families use the legacy cluster/trap block structure with native
    splitmix64 streams, and the alpha reference fixture block is written
    for n-alpha/a6 generated fixtures. Native trapped SVM selection is
    left to P8c production-basis runs.
19c. P8b-1/P8b-2: the response SVM uses the exact rank-one Hylleraas gain
    formula on orthonormal retained response candidates and checks every
    accepted gain against direct minimization; zero-gain/unselected
    candidates stop the greedy run without adding a budget error. The
    perturbative CLI `--response-svm`/job key `response_svm` solves the
    selected response through `solvePerturbativeSystemWithResponse`; the
    perturbative CSV has 47 columns (R58 appended the placement/table
    columns after response-SVM status/kets; O44 appended six force-set
    provenance columns).
19d. P8c: production-basis convergence gates use native small bases and
    publish fixed-vs-SVM and response-budget tables in `testing.md`; they
    are not fitted production tables and do not re-baseline `examples/`.
    The committed legacy reference rows remain fixture replay.
20. R100 (O33 closed): `PpiProduction.h/.cpp` provides the Gaussian
    power-2 PPIG400 fit to Nijmegen PWA LECs from
    `nnscat/src/pots/chengdu_data.f90` (1S0/3S1/3P0 through W2,
    converted by `(hbar c)^3/m_N`), maps the fitted H0 contacts to
    `SeparablePairForce` at `R = 2 hbarC/400 MeV`, fits one scalar 3NF to
    `B(3H) = 8.4818 MeV` on `trialShapes(3, spin-local range R, 80,
    38603)` (`kappa = (400 MeV/hbarC)^2`, `g3 = 36.506591799 MeV`), and
    builds a complete validated `ppi-inspired` inventory (H0 pair+3NF,
    W1 OPE central/tensor/3P0 + constant shifts + derivative contacts,
    W2 W2 1S0/3S1/SD/3P0 contacts). `OPE channel=3P0` maps to an L=1
    `3P0` `pairWaveTerms` source on table `p30` (matching R97's
    `DerivativeContact` mapping). The committed fixture
    `cpp/tests/fixtures/ppi/triton_ppig400.txt` and
    `TestProductionBasis` production rows pin the fit/fixture/rows.
    L=1 reference H0 policy is S-wave-only by design: ignored P/D/F/
    scalar/`pw:` H0 blocks are reported/warned and `--nn-require-coverage`
    fails; dynamical L=1 response and Stage A/B pair-wave sources consume
    them. R104 adds the W1 scalar 3NF `FittedShift` (`3nf-w1`) in
    W1 at the same `kappa`, `delta g3 = -8.976018381 MeV`, fitted on the
    same N=80 basis to hold `E0 + E1 = -8.4818 MeV`; the legacy
    target-force rows now include this W1 3NF row (A=3,4 explicit;
    A=5,6 cluster W1).
19f. O24 (R52-R55): reference SVM covers trapped channels (A=5 S/P with
    SvmOptions.ell, A=6 [42] with primitive scale/floor); observable
    tolerance tracks the matter radius of the target state; excited-state
    selection minimizes the variational subspace sum of the lowest
    targetLevel+1 eigenvalues (no root tracking) with the target-level
    eigenvalue reported; new response shapes are appended to basis2 and
    evaluated by rebuilding the trial L=2 blocks and sources (exact
    greedy E2Iter drop), then the retained-ket response SVM selects the
    final response.
19e. R51 (audit of R44-R50): designed shapes enter through the fixture
    schema (`basis import`, `--add-shapes`, `svm --candidates`), not only
    through generated families; n-alpha uses the full legacy cluster
    construction; `svm` output preserves input force/channel/terms/floor;
    code version and commit are stamped at build time into records,
    fixtures, checkpoints and `--version`; checkpoint v2 validates options
    and restores counters/history; response SVM status is `Converged` when
    the finite pool is exhausted to tolerance, selection uses the sum of
    per-source gains, and the full-driver comparison is opt-in. Remaining
    P8 plan gates and low findings are tracked in O24/O37.
