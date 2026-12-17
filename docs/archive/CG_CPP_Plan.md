# Gausscode C\+\+ migration and few\-body EFT implementation plan

**Audited handoff · 17 December 2026 · fewbody\-cg 0\.3\.1**

Use this document with `gausscode_121710pm.zip`\. It supersedes the first
planning draft and preserves its P0–P10 identifiers\. It is self\-contained\.
`audit.md` (this directory) records the review evidence and differences from
the original plan\. The features below are proposed unless identified as existing\.
Filed in `docs/archive/`; the work phases are tracked as O15–O26 in
`docs/open-items.md`\. An NN producer note (fdv2/nn2b) is appended as
Sec\. 13\.

## 1\. Start here

The first deliverable is a native dense calculation on a saved two\-body
basis\. Trace every factor from a primitive overlap to normalized coefficients
and a radius\. Next repeat with an antisymmetrized few\-body basis\. These two
examples establish the state and operator interfaces needed by every team\.

The objective is to solve an interacting Gaussian Hamiltonian in
a correlated\-Gaussian &#40;CG&#41; basis and treat subleading forces through
perturbation theory &#40;PT&#41;\. A generic partial\-wave two\-nucleon &#40;NN&#41;
interface supplies the reference for optimized kernels\. Introduce the
stochastic variational method &#40;SVM&#41; after the reference and response
calculations can be checked\. Throughout, LO and NLO denote leading and
next\-to\-leading order in the chosen effective field theory &#40;EFT&#41;\.

### Source of truth

- Start from the supplied archive, SHA\-256
  `d0e66b611a0f3319dcfc4db8b8000a760eaf20d4c0a4b71dc02e32253dd5f72e`\.
  Verify the live tree if it has moved on\. The ZIP contains no Git history\.
- Read `AGENTS.md`, `docs/README.md`, `docs/codestyle.md`,
  `docs/worklog.md` and `docs/open-items.md`\. Follow the existing rules
  for unstaged work, tests and generated data\. Use `docs/solver.md`,
  `docs/kernels.md`, `docs/CG_FewBody.tex`, `docs/testing.md` and
  `examples/README.md` as the implementation references\.
- The archive has a C\+\+17 Gaussian kernel for d=1…5\. Python builds the
  bases, handles spin\-local assembly, orthogonalizes, solves with dense
  SciPy `eigh` and reports levels\. Retain the blocked sweeps, the A=6
  valence\-exchange reduction and its unreduced comparison path\. An older
  Lanczos prototype is absent from 0\.3\.1\. Use the current kernel and ABI\.
- Sections 7–8 of the TeX note describe proposed operators\. At audit time
  35 existing equation labels were cited in code or tests, with 13 more
  for future work\. Preserve labels, add real citations as features land,
  and keep the note’s implementation index current\. Resolve the specific
  normalization and sign discrepancies in P3 and P5 before copying formulas\.
- This plan is filed in `docs/archive/` (historical record; do not edit
  beyond this filing note).
  Keep status in `docs/open-items.md` and append dated decisions to
  `docs/worklog.md`\. Keep test\-only generators and benchmarks outside
  production modules\. Leave Git staging, commits and pushes to the maintainer
  unless explicitly requested\.

### Delivery order and ownership

One integration owner coordinates CMake, public headers and versioned data
formats\. Each module owner supplies a numerical reference and runnable tests\.
The following dependencies refer to usable interfaces, so work can overlap\.

|ID |Owner and deliverable           |Needs                               |First review                                |
|---|--------------------------------|------------------------------------|--------------------------------------------|
|P0 |Validation and fixtures         |Archive                             |Reproducible rows and basis replay          |
|P1 |Native core and CLI             |P0 inputs                           |Dense A=2, then A=3–6 parity                |
|P2 |Linear algebra and memory       |P1 metric and apply                 |Dense vs Lanczos and streamed products      |
|P3 |Separable forces                |P1 geometry and assembly            |Analytic scalar and linear projectors       |
|P4a|NN adapter and radial quadrature|P1 typed blocks                     |Manufactured A=2 and spectator tests        |
|P4b|Spin and orbital couplings      |P1 states and projectors            |Allowed pair channels and D-sector LO blocks|
|P5 |OPE and contacts                |P4a, P4b by channel                 |Signed, normalized blocks and sources       |
|P6 |PT engine                       |P1 state and rectangular blocks     |Dense toy PT, then analytic CG and P5 forces|
|P7 |Optional acceleration           |P4a reference and P6 timing         |Matched accuracy and wall time              |
|P8 |LO and response SVM             |P1 incremental rows, P6 for response|Full-solve checks and restart               |
|P9 |Scaling and larger systems      |Validated smaller sectors           |Budgeted A=7/8 pilot                        |
|P10|Calibration and applications    |Relevant physics gates              |Parameter provenance and convergence        |

Begin P6 with small dense tests as soon as P1 exports a state\. P2 supplies
the iterative variant later\. Start P4a with analytic tables while the NN
producer is unavailable\. The first new interaction is P3\. Prioritize a
verified PT result over P7 and P8\. P10 for A=2–4 can start before P9\.

## 2\. Interfaces that must agree

Build a standalone C\+\+17 library and CLI\. Keep Python for reference generation,
analysis and optional bindings\. The proposed layout uses `cpp/include/gausscode/`
for public headers, `cpp/src/` for implementations, `cpp/app/` for the
executable and `cpp/tests/` for native tests\. Use CMake, CTest, an available
BLAS/LAPACK backend and optional OpenMP\. Select a matrix wrapper and Krylov
library after a small Linux/macOS build test\. Preserve a serial build,
opt\-in host\-specific flags, and the project’s formatting and naming rules\.

Proposed commands once the targets exist, run from the project root\.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
build/gausscode alpha --force separable --omega0 0 --shapes 620
build/gausscode a6 --omega0 0.5 1 2 4 --levels 2 --eigensolver lanczos
```

|Public object|Required information or behavior                                                                                               |
|-------------|-------------------------------------------------------------------------------------------------------------------------------|
|Geometry     |A, masses, Jacobi matrix, ordered pairs, internal subset frames and rotations                                                  |
|Basis        |Ordered SPD widths B, polynomial directions, coupling tree, orbital and internal labels, projector, scales, units and stable ID|
|Term         |Body rank, channels, EFT order, strength, units, regulator, Hermiticity, matrix provider and provenance                        |
|Metric map   |Original row IDs, all scales, discarded directions, retained map C, overlap eigenvalues and thresholds                         |
|State        |Basis ID, sector, retained eigenvector z, map back to physical coefficients c, energy, normalization and residual              |
|Run record   |Force and basis hashes, trap, solver, requested roots, precision, cutoffs, timings, peak memory and status                     |

**Operator convention\.** For basis columns B and K &#40;bra and ket spaces
here&#41;, `block(B,K,O)` returns the matrix of overlaps with O acting on K\.
`apply(B,K,O,c)` returns that block times ket coefficients\. The output is
a vector of bra matrix elements, sometimes called a dual vector\. It becomes
an orthonormal source only after applying the bra metric map’s adjoint\.
For complex states use conjugate transposes\. The normalized transition block
is `C_B† block(B,K,O) C_K`\. Record row/column order, storage and all omitted
normalization factors\. The API must handle rectangular blocks and selected
rows without allocating a square matrix\.

**Projection convention\.** Evaluate a block as a two\-sided projection
unless the reduction has been proved\. A common Hermitian projector P and
a commuting operator allow POP=OP\. This applies to the complete symmetric
interaction sum under the appropriate symmetry\. An individual labeled pair
generally fails this test\. For a fully antisymmetric bra and ket and equivalent
pairs, one can also evaluate one pair with both states projected and multiply
by the pair count\. Never combine that factor with an explicit pair sum\.
Mirror triangles only for square Hermitian blocks on the same ordered basis\.
Verify a small rectangular block against both explicit permutation sums and
its reverse adjoint, using unequal basis sizes\.

**Units\.** Use intrinsic mass\-scaled coordinates X=Jr, d=A−1,
K=ℏ²/m\_N=41\.4710733 MeV fm², $r\_\{ij\}=\\sqrt\{2\} X^T n\_\{ij\}$ and
$G\_B=\\exp&#91;\-\\operatorname\{tr\}&#40;X^TBX&#41;/2&#93;$\. Widths are in fm⁻²\. The unit
directions in `model.geometry` differ from the length\-√2 roots returned by
`internal.geometry`\. Verify this numerically\. A retained trap adds
$h\_0^2\\rho^2/&#40;2K&#41;$ with $h\_0=\\hbar\\omega\_0$ in MeV\. Trial width
parameters are independent of this trap\. A=5,6 CLI calls require positive
traps\. Energies relative to alpha use the full same\-trap alpha reference\.

## 3\. P0 and P1 · reproducible native port

### P0\. Establish the baseline

The audit passed both 15\-test modes and all 48 reference rows within the
project rules\. Reproduce these on the target machine and turn the comparison
into the standalone O01 utility\. From the package root use separate processes\.

```sh
python -c "from fewbody_cg.backend import load_kernel; load_kernel()"
FEWBODY_CG_OPENMP=0 OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests
FEWBODY_CG_OPENMP=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests
```

Run the OpenMP command where supported\. Pass `--threads 4` explicitly to
the Python CLI during comparable OpenMP runs because it sets its own default\.
Record compiler options, library versions, BLAS threads and hardware\.

1. Run the five deuteron, six charge\-radius and three A=6 commands in
   `examples/README.md` into separate temporary files or capture stdout\.
   Read each header, concatenate data rows in order and write one header\.
   Skip the documented command that appends a file to itself\. Use a fresh
   output for any combined CSV\. Keep the committed data read\-only\.
2. Check schema, 6/6/36 row counts, order, discrete columns, units, blank
   fields, finite numbers and input parameters\. Against the committed
   files require absolute energy errors ≤10⁻⁶ MeV &#40;including alpha and
   relative energies&#41; and radius errors ≤10⁻⁶ fm\. Match ranks, reporting
   a spin\-local cutoff crossing only with evidence from the spectrum\.
   The observed triton exception was 368 vs 370\. Keep the existing n–alpha
   test and export a separate fixed\-basis S/P reference\.
3. Save **the entire basis used for each parity test** via a reproducible
   test helper\. Include B, v, ordered internal labels, normalization,
   selected core indices, actual trap grid, full alpha reference and
   dimensions\. Use a versioned manifest, hashes and lossless numeric arrays\.
   Store small hand\-checkable cases plus reproducible generators for large
   fixtures outside the source tree\. Include fixed operator slices,
   unpermuted identity, null states and a reduced/full A=6 pair\.
4. Profile generation, rotation, precomputation, operator assembly, overlap
   reduction, eigensolve, observables and peak process RSS\. Use those
   measurements as the performance baseline for the same machine\.

**Two comparison modes\.** Apply strict legacy tolerances to replay of
identical bases\. Separately test native randomized generation for seed
reproducibility, distributions, prescribed shapes, nested sequences where
promised and convergence\. A matching integer seed cannot guarantee identical
NumPy, Sobol and C\+\+ sequences\. If native defaults must produce the exact
legacy rows, supply a compatible generator or an explicit replay mode\.
Document any changed default sampling and its effect\.

### P1\. Native dense calculation

|Existing code                            |Port and verify                                                                                                        |
|-----------------------------------------|-----------------------------------------------------------------------------------------------------------------------|
|`model.py`, `basis.py`                   |Constants, forces, seed minimization, compact families, pair deformations, core selection, cluster and oscillator seeds|
|`symmetry.py`, `solver.permutation_lists`|Symmetrizers, [41], [42], identity-first ordering, inverse-label transversal and summed weights                        |
|`kernels.cpp`, `backend.py`              |Native typed view of existing analytic routines and the Python ABI during coexistence                                  |
|`internal.py`, `spin_local.py`           |Signed spin/isospin permutations, four components per width, Sobol inputs, proton insertion                            |
|`solver.py`                              |Physical units, complete metric map, Ritz states, trap scans and thresholds                                            |
|`observables.py`, `cli.py`               |Matter, point-proton and charge radii, optional trap function, validation, row order and CSV fields                    |

Preserve `make_matrices` during migration\. The old row\-major output
`[n,n,8]` contains two groups of N, T/K, V/g and ρ² with the common
$&#40;2\\pi&#41;^\{3d/2\}$ removed\. The linear group is populated only for A=5\.
Keep matching scale factors in all mixed blocks\. The spin\-local A=3,4
path uses X/R and normalized primitives\. Restore K/R² and R² exactly once\.
A=2 spin\-local uses central strengths $V\_c\+V\_\\sigma$ and
$V\_c\-3V\_\\sigma$ in separate channels\. Preserve the point\-proton insertion
for the triton and the signed finite\-size terms for charge radii\.

**Return a state, including the back\-transform\.** The current
`canonical_matrices` only returns transformed operators\. Retain a map from
each retained vector to the original projected basis, including any
primitive rescaling\. If S embeds the selected indices, F is the primitive
scale, D normalizes the surviving diagonal and U contains the retained
eigenvectors of the scaled overlap, use

$$
C=F S D U,\\mathrm\{diag\}&#40;s\_\{\\rm keep\}^\{\-1/2\}&#41;,\\qquad
C^\\dagger N C=I,\\qquad c=Cz\.
$$

Here N is the input metric before F\. Use F=I when the input is already
scaled\. For A=6 use $F\_\{ii\}=\\det&#40;2B\_i&#41;^\{3/4\}$ in the legacy convention\.
Discard diagonals of F†NF at or below the larger of 10⁻¹⁵ times its largest
diagonal and the absolute floor &#40;0 normally, 10⁻⁸ for A=6, 2×10⁻⁸ for
spin\-local A=3,4&#41;\. Keep scaled eigenvalues strictly above 10⁻¹¹ times the
largest by default\. Report the cutoff neighborhood\. Test round\-trip
expectations, including an A=6 state with deleted indices\.

**Basis edge cases\.** The legacy SU&#40;4&#41; compact builder emits at least nine
seeds for A=2–4 and 30 for A=5\. A request for one shape can therefore give
a misleading count\. Size buffers from actual arrays\. Freeze legacy behavior
for replay and handle an exact\-count policy as a separate tested change\.
The A=5 spherical factors are estimates &#40;O09&#41;\. Preserve the energy\-guided
`alpha_subset` selection, including its 0, 6 and 12 MeV sample traps, the
two\-body baseline and the extra trap\-matched alpha widths for A=6\.

**Exit tests\.** Match raw slots, projected matrices, rank and unchanged
observables on replay\. Compare invariant subspaces in a degenerate multiplet\.
Native and Python paths sharing a C\+\+ kernel need independent analytic
checks\. Retain the A=2 radial and separable\-resolvent tests, Pauli\-null
tests and the reduced/full permutation comparison\. Verify at h₀=2 MeV
that the noninteracting trapped A=6 level, alpha and difference approach 19, 9 and 10 MeV\.
Exercise all five CLI commands and unsupported input handling\.

## 4\. P2 · iterative solves and memory

1. Keep a dense Hermitian reference\. Add restarted Lanczos with a tested
   library or explicit reorthogonalization\. Seek the lowest algebraic
   eigenvalues in the retained space\. Report residuals and convergence
   for every root\. Allow dense fallback only after a memory check\.
2. First apply the sum of stored operators without forming a combined
   Hamiltonian per trap\. Next stream ket tiles and accumulate
   $z\\mapsto C^\\dagger H&#40;Cz&#41;$ with bounded storage\. Cache unpermuted
   bras separately\. Generate the selected ket permutations before rotating\.
   Preserve identity\-first ordering in legacy buffers\. Reuse tiles for several
   trial vectors and strengths where useful\.
3. Explicitly budget N, C and canonical diagonalization workspace\. A streamed
   H still leaves these dense costs\. If they dominate, evaluate independent
   vector selection or a generalized eigensolver on a verified positive
   metric\. Ordinary Euclidean Lanczos on $N^\{\-1\}H$ is invalid in general\.
4. Use overflow\-checked products and wide indices before the first multiply\.
   The legacy output offset `(i*count+j)*8+k` with 32\-bit signed operands
   overflows for n≥16,385\. At n=20,000, one square double matrix is 3\.2 GB
   and the legacy eight slots are 25\.6 GB\. Guard cumulative permutation
   offsets, ABI narrowing and BLAS integer limits\. Test boundary arithmetic
   without allocating the large matrix\.
5. The old 15 MB sweep budget controls locality\. The old kernel allocates
   all projected spectators before sweeping\. Predict bytes for rotated
   widths, subset caches, retained maps, solver workspaces, result tiles
   and per\-thread buffers\. Enforce a configurable cap by tiling or refusing
   an infeasible allocation with the estimate\. Measure whole\-process RSS\.

**Exit tests\.** For identical inputs compare an assembled product, a streamed
product and the adjoint inner\-product identity with random vectors\. For
well\-conditioned double\-precision fixtures use a relative target of 10⁻¹⁰
with an absolute floor for zero\. Verify orthogonality and the retained
residual $C^\\dagger&#40;Hc\-ENc&#41;$\. Report the discarded\-space residual
separately\. Check the lowest roots against dense results within the legacy
energy budget\. Deliberately trigger nonconvergence and memory refusal\.
Record wall time per product, products per solve and peak RSS\.

## 5\. P3 · Gaussian 2NF, 3NF and 4NF

Implement the normalized spatial projector of `eq:multi-sep-force` once
for b=2,3,4\. Start with SU&#40;4&#41;\-invariant coefficients\. A term’s body rank
and perturbative order are independent configuration fields\. Preserve the
legacy local Gaussian option\.

For each unordered subset I, let r=b−1 and let U be its d×r orthonormal
Jacobi frame\. Let L be an orthonormal frame for its orthogonal complement\. With Y=UᵀX, use
$\\phi\_b=&#40;\\kappa\_b/\\pi&#41;^\{3r/4\}\\exp&#91;\-\\kappa\_b\\operatorname\{tr\}&#40;Y^T Y&#41;/2&#93;$\.
The operator is $g\_b\\sum\_I \|\\phi\_b\\rangle\\langle\\phi\_b\|\\otimes I\_\{\\rm spec\}$
with $g\_b$ in MeV\. For mass\-scaled conjugate wave numbers k, define
$\\Pi\_b^2=\\sum\_\{a=1\}^r k\_a^2/2$\. The Fourier shape is
$\\exp&#91;\-\\Pi\_b^2/\\kappa\_b&#93;$\. Thus $\\kappa\_b=\\Lambda\_b^2$ for a
Gaussian in this hypermomentum\. For b=2 this gives $\\Lambda\_2=2/R$
and for b=3 the customary $\\Pi\_3^2=p^2\+3q^2/4$ for equal masses\.
Allow independent cutoffs\. The normalized g differs from an unnormalized
momentum\-space coupling\.

For one primitive use the following equations and Cholesky solves
&#40;`eq:multi-project`, `eq:multi-project-linear`, `eq:multi-element`&#41;\.

$$
\\begin\{aligned\}
D&=I\-UU^T, & M\_B&=\\kappa\_b I\_r\+U^TBU, & W\_B&=DBU,\\
B’&=DBD\+\\kappa\_b UU^T\-W\_BM\_B^\{\-1\}W\_B^T,\\
v’&=Dv\-W\_BM\_B^\{\-1\}U^Tv, &
A\_B&=\\left&#91;&#40;2\\kappa\_b&#41;^r/\\det M\_B\\right&#93;^\{3/2\}\.
\\end\{aligned\}
$$

The full projected primitive is $A\_B G\_\{B’\}$, with the transformed
linear factor if present\. In the **legacy reduced overlap** convention,
the unit\-strength scalar element for a single subset is equivalently

$$
\\begin\{aligned\}
P\_\{kl\}&= A\_k A\_l\\det&#40;B’\_k\+B’\_l&#41;^\{\-3/2\}\\
&= f\_k f\_l\\det&#40;S\_k\+S\_l&#41;^\{\-3/2\},\\
S\_k&=L^TB’\_kL,\\qquad f\_k=A\_k/&#40;2\\kappa\_b&#41;^\{3r/4\}\.
\\end\{aligned\}
$$

Use precisely one of these forms\. Multiply the spectator form by
$&#40;L^Tv’\_k&#41;^T&#40;S\_k\+S\_l&#41;^\{\-1\}&#40;L^Tv’\_l&#41;$ for two linear factors with
the same Cartesian component\. For b=A the empty determinant is one,
the scalar spatial matrix is an outer product and the linear projection
vanishes\. For b\>A the contribution is zero\. Count each of the
$\\binom\{A\}\{b\}$ subsets once before any proved reduction\. The sum of
overlapping subset projectors need not be idempotent\.

For b=2 the code computes $f\_B=&#91;\\sqrt\{2\\kappa\}/&#40;\\kappa\+n^TBn&#41;&#93;^\{3/2\}$\.
Correct the misleading square\-root\-of\-amplitude explanation in
`docs/kernels.md` and `kernels.cpp` when porting\. Preserve the arithmetic\.
For higher orbital angular momenta evaluate the conditional Gaussian
moments\. In general, evaluating a polynomial at the mean omits its
covariance terms\.

**Independent check\.** Write each original B in the &#40;U,L&#41; frame with
blocks $&#40;D\_i,F\_i; F\_i^T,G\_i&#41;$, where $D\_i$ acts on internal rows\.
Set $\\kappa=\\kappa\_b$\. Direct integration over independent incoming and outgoing internal rows
and common spectators gives

$$
J\_*=*
*\\begin\{pmatrix\}*
*D\_k\+\\kappa I&0&F\_k\\*
*0&D\_l\+\\kappa I&F\_l\\*
*F\_k^T&F\_l^T&G\_k\+G\_l*
*\\end\{pmatrix\},\\qquad*
*P\_\{kl\}=\\left&#91;&#40;2\\kappa&#41;^r/\\det J\_*\\right&#93;^\{3/2\}\.
$$

Embed each linear direction in its own internal slot and the shared
spectator slot and contract with $J\_\*^\{\-1\}$\. Test unequal widths, mixed
internal–spectator blocks, rotated U, b=A and A\>b\. Check b=2 against the
old implementation and positive semidefiniteness for positive strength\.
Use scaled error ≤10⁻¹¹ on well\-conditioned fixtures\. Verify the zero\-coupling
limit, full permutation sums, free and trapped A=3,4 and small trapped A=5,6\.
Apply active many\-body terms consistently to the alpha threshold and any
energy\-based core selection\. If selection uses a fixed proxy, record its
Hamiltonian and keep the physical threshold solve separate\.

## 6\. P4 · generic NN reference and angular momentum

### P4a\. Momentum convention and numerical path

Accept energy\-independent Hermitian partial\-wave kernels
$V^\{sjt\}\_\{\\ell’\\ell\}&#40;p’,p&#41;$, outgoing bra first\. Initially assume
conserved pair spin and isospin\. Flag unsupported mixing and record the
partial\-wave truncation\. For the actual NN program, obtain the producer’s
units, state phases, measure, grid, normalization, regulator, included
orders and whether quadrature factors are already included\. No producer
was present in the archive\. Keep independent manufactured tests available\.

Use unweighted internal radial matrix elements with states normalized to
$\\delta&#40;p’\-p&#41;/p^2$, measure $p^2dp$, unit\-normalized spin\-angular
harmonics, p in fm⁻¹ and kinetic energy Kp²\. Here V has units MeV fm³,
and the coefficients of two momentum powers have units MeV fm⁵\.
Convert any $2/\\pi$, $&#40;2\\pi&#41;^3$, momentum units and phase choices
at the adapter boundary\. Never apply an already included regulator twice\.
The manifest should include schema version, channel labels, grid and weight
type, operator order, cutoff, units and whether a block is raw or weighted\.
Reject inconsistent grids, missing required channels or undocumented tails\.

In the note’s `eq:partial-fourier`, $s=r\_\{ij\}/\\sqrt\{2\}$ and
$k=\\sqrt\{2\}p$\. With a unitary Fourier transform in s alone and fixed spectators Z,
the wave function in the physical p measure is

$$
F\_B&#40;\\mathbf p,Z&#41;=2^\{3/4\}\\widetilde G\_B&#40;\\sqrt\{2\}\\mathbf p,Z&#41;\.
$$

This factor belongs on each transformed side, or equivalently in a consistently
transformed kernel and integration measure\. Verify Parseval and the free
kinetic energy\. With $Y\_\{00\}=1/\\sqrt\{4\\pi\}$, a unit\-normalized pair
form factor has radial component
$u\_0&#40;p&#41;=\\sqrt\{4\\pi\}&#40;2/&#40;\\pi\\Lambda^2&#41;&#41;^\{3/4\} e^\{\-p^2/\\Lambda^2\}$\.
Use $g u\_0&#40;p’&#41;u\_0&#40;p&#41;$ for the first manufactured S\-wave block\.
It must reproduce the normalized two\-body projector at fixed g\.

Project both primitives onto pair spin\-angular channels, integrate common
spectators analytically and contract the transition density with V\.
For dp weights $w\_i$ put $d\_i=w\_i p\_i^2$\. The matrix element is

$$
\\sum\_\{\\alpha’,\\alpha,i,j\} d\_i d\_j
K\_\{kl\}^\{\\alpha’\\alpha\}&#40;p\_i,p\_j&#41; V\_\{\\alpha’\\alpha\}&#40;p\_i,p\_j&#41;\.
$$

Here K with channel indices is the spectral kernel from the projected
bra and ket, distinct from the kinetic constant\. Pair angular sums include
magnetic quantum numbers and spectator couplings\. For scalar orbitals the
spatial dependence after spectator elimination is proportional to
$e^\{\-a p’^2\-bp^2\+c\\mathbf p’\\cdot\\mathbf p\}$\. Its angular reduction
uses modified spherical Bessel functions\. Use scaled functions, correct odd
parity when c is negative and explicit zero\-argument limits\. Include all
normalizations and tensor moments\. The two remaining radial quadratures
have fixed dimension while the channel and permutation sums grow with A\.

**Exit tests\.** Reproduce the analytic separable and local Gaussian
matrix elements for A=2 and an A=3 case with nonzero spectator correlations\.
Test an unequal\-grid or unequal\-momentum S–D element and its adjoint\.
Refine the mesh, upper limit and partial\-wave cutoff independently\. Check
a withheld interpolation point\. Compare imported blocks against the producer
once available\. Keep raw reference quadrature selectable for diagnostics\.

### P4b\. Orbital, spin and isospin space

Use fixed total J, parity and T or specified charge labels\. Couple solid
harmonics of one or more global vectors to explicit spin and isospin with
the signed antisymmetrizer\. Label the pair by ℓ,s,j,t separately from total
L,S,J,T\. Enforce odd ℓ\+s\+t for an antisymmetric pair in isospin notation\.
Keep the SU&#40;4&#41; shortcut for its validated sectors\. Show how a normalized
spatial LO state is embedded in the explicit internal basis before computing
a spin\-dependent source\. For A=3,4 check the internal combination in
`eq:internal-basis` and its norm\. Verify cross\-block normalization against
the full signed sum\.

|First use   |Input and required response                                                                                        |
|------------|-------------------------------------------------------------------------------------------------------------------|
|A=2 deuteron|³S₁ and ³D₁ at j=1, t=0. Separate ¹S₀ and ³P₀ controls                                                             |
|Triton      |L=0, S=1/2 to L=2, S=3/2 at J=1/2, T=1/2                                                                           |
|Alpha       |L=S=0 to L=S=2 at J=0, T=0                                                                                         |
|A=5,6       |Preserve the old SU(4) sectors first. Resolve J and the allowed internal partners before spin-dependent predictions|

For every response channel implement its own N, T, retained trap and **all**
**active LO interactions**, plus the cross\-basis transitions\. A tensor source
by itself cannot determine the PT2 denominator\. Verify angular recoupling,
Pauli\-null states, and matching SU&#40;4&#41; subspaces using the same basis\.
For a completely symmetric A=3,4 spatial LO state, the ³P₀ source vanishes
by pair exchange\. Use an allowed A=2 ³P₀ state for a nonzero test\.

## 7\. P5 · EFT operators, signs and order

Use the standard Gaussian $f\_\\Lambda&#40;p&#41;=e^\{\-p^2/\\Lambda^2\}$ on each
external leg for the new NN operators\. The legacy multiplicative local
Gaussian is a separate model\. The link $\\Lambda=2/R$ applies to the
separable pair form factor\. Keep the quartic regulator deferred\.

Configure the operator inventory independently of the ordering prescription\.
The perturbative\-pion &#40;PPI&#41; option is a proposed second mode\. Keep the
SU&#40;4&#41; study available for the initial development and all regression tests\.

|Choice               |Iterated H₀                                                                         |First perturbation                                                                                                        |
|---------------------|------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------|
|SU(4) study          |Common NN strength, optional scalar 3NF and optional model 4NF, kinetic and trap    |Explicitly selected corrections                                                                                           |
|PPI-inspired counting|Independent singlet and triplet separable NN strengths, scalar 3NF, kinetic and trap|OPE, selected derivative terms, order-specific shifts of lower contacts and 3NF as fitted, and 4NF at NLO where applicable|

For the second choice add singlet and triplet **separable** projectors with
independent coefficients\. Check $C\_0^\{s\}=C\_s\-3C\_t$ and
$C\_0^\{t\}=C\_s\+C\_t$ in the paper’s convention\. Convert once between a
normalized projector and an unnormalized contact\. The current spin\-local
solver has a different radial form\. The equal\-strength limit must recover
the SU&#40;4&#41; result in equivalent spaces\. Keep 4NF placement configurable
and prevent double counting of a fitted term\. An iterated 4NF changes the
reference Hamiltonian and must be identified in the run record\.

Use [Lyu et al\. &#40;2025&#41;](https://arxiv.org/abs/2511.12522), Eqs\. &#40;1&#41;–&#40;4&#41;,
the four\-body discussion around Figs\. 3–4, supplemental Eqs\. &#40;15&#41;–&#40;19&#41;
and Table SMI\. The paper uses a quartic regulator, so adopting this ordering
with a Gaussian requires new fits\. The following table uses the **paper’s**
**coefficient signs** after matching phases, normalization and units\. Common
leg factors are suppressed\.

|Outgoing ← incoming|Reduced kernel     |(s,t)|
|-------------------|-------------------|-----|
|¹S₀ ← ¹S₀          |$C_{2,s}(p’^2+p^2)$|(0,1)|
|³S₁ ← ³S₁          |$C_{2,t}(p’^2+p^2)$|(1,0)|
|³P₀ ← ³P₀          |$C_{P0}p’p$        |(1,1)|
|³D₁ ← ³S₁          |$-C_2^{SD}p’^2$    |(1,0)|
|³S₁ ← ³D₁          |$-C_2^{SD}p^2$     |(1,0)|

The two mixing rows share one coefficient\. The positive signs in the
current note’s `eq:derivative-contacts` and `eq:sd-separable` use
$C\_\{SD\}^\{\\rm note\}=\-C\_2^\{SD\}$ in otherwise identical conventions\.
Document this identity beside both equations\. A supplied matrix already
contains its sign\. Apply any rephasing of a D basis state to **all**
operators and states, including OPE\. Check at unequal p and p′ against
an independently signed reference\. Hermiticity alone misses a simultaneous
sign flip\.

Compute S derivatives by differentiating an unnormalized leg with respect
to $\\Lambda^\{\-2\}$ with a minus sign\. A normalized form factor has an
additional derivative of its prefactor\. Use $pY\_\{1m\}$ coupled to s=1,
j=0 for ³P₀ and $p^2Y\_\{2m\}$ coupled to s=1, j=1 for the D leg\.
Check the radial factor and spin coupling separately\.

For static one\-pion exchange &#40;OPE&#41; use $\\mathbf q=\\mathbf p’\-\\mathbf p$\. With
$\\langle\\mathbf r\|\\mathbf p\\rangle=&#40;2\\pi&#41;^\{\-3/2\}e^\{i\\mathbf p\\cdot\\mathbf r\}$, write the standard momentum\-transfer
potential in a delta\-normalized plane\-wave matrix as

$$
\-\\frac\{&#40;\\hbar c&#41;^3\}\{&#40;2\\pi&#41;^3\}\\frac\{g\_A^2\}\{4f\_\\pi^2\}
\\boldsymbol\\tau\_i\\cdot\\boldsymbol\\tau\_j,
\\frac\{&#40;\\boldsymbol\\sigma\_i\\cdot\\mathbf q&#41;
&#40;\\boldsymbol\\sigma\_j\\cdot\\mathbf q&#41;\}\{q^2\+\\mu\_\\pi^2\}
f\_\\Lambda&#40;p’&#41;f\_\\Lambda&#40;p&#41;\.
$$

Here $f\_\\pi$ is in MeV and $\\mu\_\\pi=m\_\\pi c^2/&#40;\\hbar c&#41;$ in
fm⁻¹\. Project the angular functions in this convention before comparing
with radial tables\. Retain the spin\-spin short\-range piece in the note’s
convention\. Any alternative subtraction needs a matching contact definition\.
Check central and tensor terms separately\. For an optimized implementation
use `eq:ope-schwinger` and `eq:ope-source`\. Eliminate shared spectators
analytically, evaluate the remaining pair Gaussian moments at fixed Schwinger
parameter and perform one real quadrature\. Converge the endpoints and mesh
against P4a\.

**Exit tests\.** Compare all four contact operators and both OPE components
against direct quadrature at primitive, projected and source level\. Check
the signed S–D block, a mixed PT2 insertion, and a deuteron mixing observable
with explicit mixing\-angle convention\. The orbital tensor has zero diagonal
in a pure total L=0 space\. Demand a nonzero transition to an allowed D state\.
Record whether the reference was manufactured or supplied by the NN producer\.

## 8\. P6 · perturbation theory before SVM

### P6a\. Define the finite problem

Use $H&#40;\\lambda&#41;=H\_0\+\\lambda W\_1\+\\lambda^2 W\_2$\. H₀ includes the
interacting LO force and any retained trap\. For an isolated, normalized
ground state in a fixed symmetry sector, use intermediate normalization,

$$
\\begin\{aligned\}
Q&=1\-\|0\\rangle\\langle0\|,\\qquad E\_1=\\langle0\|W\_1\|0\\rangle,\\
Q&#40;H\_0\-E\_0&#41;Q\|\\psi\_1\\rangle&=\-QW\_1\|0\\rangle,\\qquad
\\langle0\|\\psi\_1\\rangle=0,\\
E\_2&=\\langle0\|W\_2\|0\\rangle\+\\langle0\|W\_1\|\\psi\_1\\rangle\.
\\end\{aligned\}
$$

Report E₀, E₁, the direct W₂ term, the iterated W₁ term and cumulative
energies separately\. If W₂ is absent, mark the result as the iteration of
W₁\. Only the iterated contribution has a nonpositive sign for a gapped
ground state\. A complete EFT order needs every assigned operator and
counterterm at that order\. Keep the basis, fitted parameters and metric
cut fixed while varying λ for validation\.

**First benchmark\.** Diagonalize H₀ in one retained space containing the
reference and all allowed response sectors\. Use exactly that space in
the spectral sum, projected solve and full diagonalizations at ±λ\.
Construct the response as the retained orthogonal complement\. Check that
the state tracked as λ changes has the intended quantum numbers\.

**Independent response spaces\.** Let R collect the proposed response kets,
and let the normalized reference use the P1 state map\. Build

$$
\\begin\{aligned\}
d&=R^\\dagger\|0\\rangle, & w&=R^\\dagger W\_1\|0\\rangle,
& r&=R^\\dagger&#40;H\_0\-E\_0&#41;\|0\\rangle,\\
N\_Q&=R^\\dagger R\-dd^\\dagger, &s&=w\-d E\_1,\\
A\_Q&=R^\\dagger&#40;H\_0\-E\_0&#41;R\-rd^\\dagger\-dr^\\dagger \.
\\end\{aligned\}
$$

The last line uses $E\_0=\\langle0\|H\_0\|0\\rangle$\. Check the reference
residual against the enlarged space in the retained metric\. A nonzero
residual matters even for positive A\_Q\. If it is significant, solve H₀
again in the union of the LO and response spaces, rebuild all sources,
and confirm stability\. A different L or S sector can be decoupled from
the LO block by symmetry\. A restricted response gives a Galerkin estimate
of the full correction, exact in the full finite model only when the
first\-order solution is captured\. Vary reference and response cutoffs
and dimensions independently\. Report the resulting change in E₂\.

Remove dependent directions of N\_Q before solving\. For a retained map
$C\_Q^\\dagger N\_Q C\_Q=I$, solve

$$
&#40;C\_Q^\\dagger A\_Q C\_Q&#41;y=\-C\_Q^\\dagger s,\\qquad x=C\_Qy,\\qquad
\|\\psi\_1\\rangle=QRx,\\qquad E\_\{2,\\rm iter\}=s^\\dagger x \.
$$

Return both the R coefficients and the reference subtraction
$\-\|0\\rangle d^\\dagger x$\. Test a response basis containing the
ground state itself and a case with no retained response direction\.
For an empty response space distinguish an exact symmetry zero from an
insufficient basis\. Diagnose unexpected negative or near\-zero curvature\.
Treat degeneracy within the target sector with a reference subspace and
effective Hamiltonian before assigning individual corrections\. Excited
states may have an indefinite reduced operator\. Defer those solves until
the corresponding branch and denominator tests exist\.

### P6b\. Cost and solver

- Contract W₁ from LO coefficients to response bras in rectangular tiles\.
  E₁ also needs a reference expectation if the LO bra is absent from R\.
  The direct W₂ insertion has its own cost\. For fixed states and parameters,
  retain sources and keep quadrature outside the response iterations\.
  Cache keys include basis, state, regulator, quadrature and operator IDs\.
- Compare a dense solve with conjugate gradients in the positive retained
  space\. Check the actual projected residual, normalization and gap\.
  For small tests target a relative residual ≤10⁻¹⁰ for nonzero sources\.
  If the minimum retained gap is δ, a residual of norm η in the whitened
  solve bounds the solution error by η/δ\. Use a separate absolute check
  on symmetry\-zero sources\.
- Solve for individual sources in one common retained response space\.
  For tensor OPE and SD report $s\_\\pi^\\dagger x\_\\pi$,
  $2\\operatorname\{Re\}s\_\\pi^\\dagger x\_\{SD\}$, and
  $s\_\{SD\}^\\dagger x\_\{SD\}$\. Verify reciprocity and the combined source\.
  Include all allowed cross terms in the total W₁ result\. Instrument the
  expensive provider and verify its call count stays fixed as the linear
  iteration count changes\. Higher orders can require W₁ on corrected states\.

### P6c\. Test vectors and observables

Use MeV in the following small matrices\. Check them in an orthonormal basis
and after a nonsingular, nonorthogonal change of basis, transforming the
overlap and every operator by the same congruence\.

|Test                     |Construction                                                                                                             |Expected                                                       |
|-------------------------|-------------------------------------------------------------------------------------------------------------------------|---------------------------------------------------------------|
|Direct and iterated terms|H₀=diag(0,2,4), W₁ couples 0 to the excitations with 1 and 2, $(W_2)_{00}=0.25$, other entries zero apart from transposes|E₁=0, $E_{2,\rm iter}=-1.5$, E₂=−1.25                          |
|Missing excitation       |Same reference, response contains only the 2 MeV excitation                                                              |E₂=−0.25 in that space even with zero solve residual           |
|Nonstationary reference  |H₀ rows (0,0.2) and (0.2,2), reference first coordinate, response second, W₁ off-diagonal 1                              |Residual 0.2, re-solve before PT. True E₁≈−0.196116            |
|Signed interference      |Gap 2, off-diagonal transitions 1 and −0.5, W₂=0                                                                         |Combined E₂=−0.125. Reversing only the second sign gives −1.125|

Use $&#91;E&#40;h&#41;\-E&#40;\-h&#41;&#93;/&#40;2h&#41;$ and
$&#91;E&#40;h&#41;\+E&#40;\-h&#41;\-2E&#40;0&#41;&#93;/&#40;2h^2&#41;$ for E₁ and E₂\. The latter is half the
second derivative\. Sweep h to find a stable interval above cancellation
error\. Cross\-check an analytic A=2 perturbation, then A=3,4 including
tensor sectors\. For the retained spectral sum include every allowed
intermediate state except the reference\.

For $O=O\_0\+\\lambda O\_1$, compute
$\\delta O=\\langle0\|O\_1\|0\\rangle\+2\\operatorname\{Re\}\\langle0\|O\_0\|\\psi\_1\\rangle$\.
For radii expand the mean square first and use
$\\delta r=\\delta\\langle r^2\\rangle/&#40;2r\_0&#41;$ for positive r₀\.
Check the proton projector and one\-body corrections against direct
diagonalization\. Preserve a general insertion path for pair densities\.
Extend to A=5,6 after resolving the physical sectors\. Expand the same\-trap
alpha threshold at the same order and subtract coefficient by coefficient\.

## 9\. P7 · accelerate only measured bottlenecks

Keep P4a as the reference provider\. Time the entire source construction
and end\-to\-end solve at matched accuracy before optimizing\. With the P4a
measure, form $D\_\{ii\}=p\_i\\sqrt\{w\_i\}$ and diagonalize the Hermitian
block $DVD$ on the positive\-weight subgrid, including coupled channels
together\. Retain both signs of significant eigenvalues\. A singular value decomposition of a
rectangular block must preserve its reverse adjoint\. Handle p=0 or zero
weights by excluding them from division and obtaining endpoints from the
original model or the regular low\-p limit\. Separable numerical factors
can reduce storage while leaving nontrivial spectator integrals\.

Use polynomial Gaussians for a fully analytic approximation,

$$
g\_\{\\ell an\}&#40;p&#41;=p^\{\\ell\+2n\}e^\{\-\\beta\_a p^2\},\\qquad
V\_\{\\ell’\\ell\}&#40;p’,p&#41;\\simeq\\sum\_\{a n,b m\}
g\_\{\\ell’an\}&#40;p’&#41;,L\_\{\\ell’an,\\ell bm\},g\_\{\\ell bm\}&#40;p&#41;\.
$$

Real positive widths and Hermitian L give controlled fits to the selected
momentum range\. The n=1 S leg generates the derivative contact exactly
when paired with n=0 at the regulator width\. Monitor conditioning and
cancellation\. At fixed physical parameters test withheld off\-shell points,
NN phase shifts and mixing, deuteron properties, individual CG blocks,
and ³H/⁴He sources and PT energies\. Record error vs rank, wall time and
memory\. Refitting would mask the error of an approximation to a fixed force\.
A change of regulator is a separate fit\. Defer the super\-Gaussian study\.
If resumed, a signed M\-term expansion on each leg can cost M² Gaussian
terms per element\.

## 10\. P8 · stochastic variational selection

### P8a\. Reference state

Use the existing compact, prescribed pair and cluster families as seeds\.
The original `alpha_subset` ranks members of a fixed pool by a two\-state
estimate\. General SVM samples fresh candidates and uses feedback from the
target state\. Preserve the existing basis mode as a control\.

1. Sample SPD widths from positive pair weights spanning the intrinsic
   space, a positive baseline plus deformations or a Cholesky construction\.
   Include allowed global vectors and spin couplings\. Record the candidate
   distributions, scales, count, seed and deterministic tie\-breaker\.
2. Compute candidate overlap and H rows and self\-elements\. Against retained
   orthonormal columns U, the residual norm squared is
   $\\langle g\|g\\rangle\-\|U^\\dagger g\|^2$\. Reject near\-zero values
   relative to the original norm\. Use normalized residuals when scoring\.
3. In a **complete retained Ritz eigenbasis** one extra independent vector
   gives an arrowhead eigenproblem\. With only a few Lanczos roots this is
   a screening estimate\. Recheck the winning candidate in the full accepted
   space\. A shape carrying multiple internal components needs a block update\.
   Computing O&#40;n&#41; new operator elements does not bound all scoring work\.
4. Accept after a full objective check\. Reuse accepted rows and periodically
   test factorization drift\. Exact variational monotonicity requires nested
   retained spans\. A repeated relative overlap cutoff can remove a previous
   direction\. Preserve the accepted span or record the change and recompute
   both scores in a common space\. Apply the same rule to replacement moves\.
5. Checkpoint widths, labels, accepted IDs, generator state, Hamiltonian and
   basis hashes, metric settings, energy and rejections\. Compare restart with
   an uninterrupted run\. Use deterministic reduction for parallel candidates\.

Before each run specify energy and observable tolerances, a window of
batches, seed repeats and resource limits\. Report convergence, stagnation
and budget exhaustion separately\. Compare against fixed CG at equal
dimension and at matched accuracy on A=2–4, then on trapped channels\.
Excited states need a root\-tracking or subspace objective\.

### P8b\. Response state

Freeze the LO state and the perturbation\. Optimize the Hylleraas functional
$F=x^\\dagger A x\+2\\operatorname\{Re\}&#40;x^\\dagger s&#41;$ with positive
A on Q\. Its minimum in a chosen trial space is the corresponding iterated
W₁ contribution\. With exact fixed reference and nested responses, enlarging
the space can only lower this estimate\. Recompute the reference and sources
if the P6 stationarity test fails\.

For a new independent projected candidate let the enlarged A have blocks
$&#40;A,b; b^\\dagger,a&#41;$ and the enlarged source be $&#40;s,u&#41;$\. The exact
change after minimizing over all coefficients is

$$
\\Delta F=\-\\frac\{\|u\-b^\\dagger A^\{\-1\}s\|^2\}
\{a\-b^\\dagger A^\{\-1\}b\}\.
$$

Use existing solves, test the denominator and compare this formula with
direct minimization for small batches\. Source assembly is needed for every
new candidate\. Cache accepted entries\. If several contributions will be
combined, re\-evaluate them in the same final response space\. Check the
central, tensor and interference terms separately against a large fixed
basis\. A small net correction can hide two poorly converged components\.

## 11\. P9 and P10 · scaling and scientific use

**P9 — Pilot larger systems\.** Begin with A=7 or 8 in a declared J, parity
and isospin sector, with physically justified core and compact inputs\. A=8
has 40,320 full permutations and A=12 has 479,001,600\. The current spatial
projectors stop at A=6\. Enlarging a matrix template alone cannot define the
next symmetry sector\. Specify its permitted symmetry, verify Pauli\-null
examples and noninteracting trap levels, then test exact orbit or cluster
reductions against brute force on tractable examples\. A width invariant under
an exchange can still have a direction or spin state that changes sign\.

On the intended 64 GB Intel i9 machine measure per\-sector primitive and
projected counts, retained rank, actual permutations per shape, subsets,
channels, tile traffic, Krylov iterations, wall time, peak RSS and error under
basis growth\. Compare 1 and several OpenMP threads with controlled BLAS
threads\. Include the unreduced small case\. Decide whether A=9–12 is viable
from these data and the candidate symmetry algorithm\. Keep resource
feasibility and convergence of the physical result as separate judgments\.

**P10 — Calibration\.** Start as early as the relevant small\-A gates permit\.
Use the NN producer for calibration and declare cutoff, unit conventions,
order, singlet/triplet scattering lengths and effective ranges, selected
³P₀ and S–D observables, fit data and uncertainty model\. Exact SU&#40;4&#41;
with a single common S strength cannot independently fit the two scattering
lengths\. Define how symmetry breaking enters before choosing fit targets\.
Choose 3NF and 4NF inputs with the maintainer\. Record which energies and
radii are predictions\. Compare cutoff dependence after refits and convergence
at fixed parameters\. New terms can change the selected core subset and
trap threshold\. Recompute or explicitly freeze the selected trial basis
when reusing unit\-strength matrices\.

For trapped n–alpha scattering, track levels in the correct channels,
subtract the same\-order trapped alpha energy and assess finite\-trap
dependence at matched scattering energy below applicable inelastic
thresholds\. The old SU&#40;4&#41; P level supplies no spin\-orbit splitting\.
The A=6 quantity E₆−Eα is distinct from an alpha\+d threshold, which also
requires the trapped dimer\.

## 12\. What each agent hands back

- Scope, baseline identifier, actual modules touched, conventions and
  resolved interface decisions\. Retain existing project checks and map
  each implementation to the corresponding equation labels\.
- Reproduction commands, test cases, maximum discrepancies and the
  remaining numerical controls\. Use the existing tolerances for unchanged
  behavior\. New numerical targets in this plan are proposed starting
  points for well\-conditioned controls\. Declare observable error budgets
  before production runs and test convergence under refinement\.
- For performance claims include host, build, thread counts, timing
  breakdown and peak memory at matched accuracy\. Identify any fallback\.
- Report remaining inputs explicitly, especially NN producer metadata,
  physical calibration choices and any unvalidated sector\. Update the
  project register and dated handoff\. Keep provisional data separate
  from the existing reference rows\.

The first integrated review should show a normalized native A=2 state, an independent
matrix\-element check, and a projected perturbative test on that state\.
This makes the later tensor, many\-body and SVM work independently testable\.
## 13\. Producer note: fdv2/nn2b (added 17 December 2026)

The audit recorded that the NN producer and its normalization, partial-wave
phases, quadrature weighting and regulator status were unavailable. The
producer is the `nn2b` module of the faddeev repository,
`../faddeev/fdv2/nn2b/` (memo `../faddeev/fdv2/doc/nn2b.md`). This section
records what P4a/P5 need from it. Paths here are relative to the two
repositories, not to `docs/archive/`.

### Build and interface

- Library: `make -C ../faddeev/fdv2 lib` builds `fdv2/nn2b/obj/libnn2b.a`
  (C++17, self-contained; LAPACK only for an opt-in dense-backend check).
  Public headers in `fdv2/nn2b/inc/`; shared scalar types in
  `fdv2/inc/Types.h`. Link it into the native gausscode tree, or export
  tables through an exporter modelled on `fdv2/nn2b/app/DumpPW.cpp`.
- Potential: `nn2b::PartialWavePotential<CR>::matrix(chn, p', p, V[2][2])`
  returns
  $V_{ab}(p',p)=\langle l_a s j|V|l_b s j\rangle(p',p)$ for a
  `TwoBodyChannel(l,s,j,t)` with coupled components `a,b` in the channel's
  canonical order (smaller $l$ first). `element(lp,l,s,j,t,p',p)` and
  `fillTable(chn, pmesh, out)` are built on it. Full off-shell, real or
  complex momenta, stateless.
- Orders: `OrderedPWPot` stores $V^{(0)},V^{(1)},V^{(2)}$ (LO, NLO, N2LO)
  separately, matching the plan's `Term.EFT order` and the H0/W1/W2 split of
  P6. `LippmannSchwinger<CR>` consumes any `PartialWavePotential`.
- Channels: `TwoBodyChannel` enforces $s,t\in\{0,1\}$, the triangle rule and
  pair antisymmetry $(-1)^{l+s+t}=-1$; tensor partners (3S1–3D1, 3P2–3F2)
  are one coupled channel. Labels `"1S0"`, `"3S1"`; `gen2NChannels(jmax,lmax)`
  enumerates.
- Presets (`PotProvider.h`): `mmwly_<Lambda>`, $\Lambda\in\{350,400,600,800,
  1200,1600,2000,3200\}$ MeV (Chengdu MMWLY LO/NLO/N2LO: LO `opec0` = OPE +
  contact; NLO = OPE on the NLO waves plus 1S0 and 3S1–3D1 contacts; N2LO =
  `tpe0contactn2lo` and `contactq0` with C2, D, E coefficients including the
  S–D term), `vlbar_<Lambda>`, `pionlessQ_<Lambda>`; bare `ope`/`tpe0` via
  family skeletons.
- Regulator: applied per leg inside the presets (`RegulatedPWPot`), default
  Gaussian-4 $e^{-(p/\Lambda)^4}$ (`RegSpec`: `regulator`, `Lambda_reg`,
  `gaussian_power`; `none` and dipole available). LECs of the presets belong
  to power 4; the P5 Gaussian $e^{-p^2/\Lambda^2}$ is a separate fit (P10).
  Never apply a regulator twice.
- Exporter template: `DumpPW` writes `CHANNEL`, `NMESH`, `MESH`, `BLOCK a b`
  text tables on a declared mesh for one OPE-shaped potential; generalise it
  for the presets and add the manifest below.

### Conventions at the adapter boundary

| item | nn2b | gausscode (P4a) |
|---|---|---|
| units | $\hbar c=1$, MeV; $p$ in MeV | $p$ in fm$^{-1}$: $p_{\mathrm{fm}^{-1}}=p_{\mathrm{MeV}}/197.3269804$ |
| potential | MeV$^{-3}$ with $p$ in MeV | MeV fm$^3$: $(\hbar c)^3$ converts |
| measure | $\int dq\,q^2$, states $\delta(p'-p)$ normalised; no $2/\pi$ | same measure, $d_i=w_ip_i^2$ |
| kinematics | LS equation $k^2=m_NE$, eq. two-body-lse | mass-scaled $s=r_{ij}/\sqrt2$, $k=\sqrt2p$, $2^{3/4}$ per transformed side |
| constants | $m_N=939.0$, $m_\pi=138.03$, $g_A=1.29$, $f_\pi=92.4$ MeV (`PhysConst`) | $K=41.4710733$ MeV fm$^2$ implies $m_N=938.90$ MeV; fix one side in the manifest |
| table | raw, unweighted $V_{ab}(p'_i,p_j)$, bra first | unweighted before $w_ip_i^2$ weights |
| regulator | included ($e^{-(p/\Lambda)^4}$ per leg) | recorded, not reapplied |
| phases | coupling scheme of faddeev-note [eq:ls-coupling, eq:jj-coupling]; mixing side-bands: $P_{j-1}$ carries bra $p'^2$, $P_{j+1}$ ket $p^2$ for $\langle(j+1)1j,p'|V|(j-1)1j,p\rangle$; `element()` swaps momenta for the bra $=j-1$ orientation | must match; check at unequal $p',p$ |

**Manifest for exported tables.** Schema version; producer (fdv2 commit/date,
nn2b header hash); family/preset name and $\Lambda$; regulator kind, power
and per-leg status; included orders; PhysConst values used; channel list
(`label, s, j, t`, component $l$ values); momentum grid in MeV (and fm$^{-1}$
after conversion), weight type or `raw`; unit conversion factors applied;
whether the $2^{3/4}$ leg factor is included (it is not in raw nn2b tables);
SHA-256 of the producer and the table. Reject inconsistent grids, missing
channels and undocumented tails.

### S–D sign reference (audit finding 1)

The N2LO 3S1–3D1 block of `mmwly_<Lambda>` contains the Chengdu MMWLY $sd$
term with its sign and momentum assignment already fixed and validated
against the nnscat references. An imported $V_{SD}(p',p)$ at unequal momenta
is therefore the independently signed reference demanded by the audit: the
analytic P5 implementation must match it after converting coefficients once
($V_{DS}=-C_2^{SD}p'^2$, $V_{SD}=-C_2^{SD}p^2$; $C_{SD}^{\rm note}=-C_2^{SD}$).
Check both component orders.

### First P4a/P5 checks with the producer

1. A=2 deuteron 3S1–3D1 block from `mmwly_600` (and an OPE-only family) on a
   declared mesh, converted to fm$^{-1}$ and MeV fm$^3$; compare the 1S0 and
   3S1 diagonal blocks with direct quadrature of the analytic P5 kernels at
   identical external momenta.
2. The signed off-diagonal $V_{SD}(p',p)$ at unequal momenta against the
   analytic separable/contact form (both orders), plus its adjoint.
3. A=2 Parseval and free kinetic energy with the $2^{3/4}$ leg factor.
4. A=3 spectator test with nonzero spectator correlations (manufactured
   OPE-shaped kernel) before any production table.
