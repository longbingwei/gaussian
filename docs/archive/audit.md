# Audit of the Gausscode C++ and EFT plan

**Verdict — proceed with baseline capture and a native dense solver.**
Give implementation agents the audited plan for the physics extensions.
The original roadmap is sound in outline, but an implementer could follow
it literally and reverse a tensor interference term, misnormalize a
force or validate PT in different variational spaces.

Reviewed on 17 December 2026 against the supplied 0.3.1 archive. Line
numbers refer to the original CG_CPP_Implementation_Plan.md and paths
under gausscode/. The companion CG_CPP_Implementation_Plan_v2.md retains
the P identifiers. The archive, theory note and original plan are
unchanged.

## Findings that affect results

### 1. Fix the sign convention before importing S–D couplings · P5, lines 462–479

The first draft attributed the positive off-diagonal form in the plan
and note to Lyu et al. The paper explicitly uses the opposite sign in
its definition of the coefficient. In a common partial-wave phase and
normalization, [Lyu et al., supplemental Eq. (16)](https://arxiv.org/pdf/2511.12522#page=7)
has $V_{DS}=-C_2^{SD}p'^2$ and $V_{SD}=-C_2^{SD}p^2$, before leg
regulation. The note's eq:derivative-contacts and eq:sd-separable work
with $C_{SD}^{\rm note}=-C_2^{SD}$. A table of matrix elements already
contains the sign. Convert coefficients once, and apply channel phase
changes consistently to every operator.

A sign error survives Hermiticity and a contact-only PT2 check. With a
two-state gap of 2 MeV, a tensor transition of 1 MeV and a contact
transition of ±0.5 MeV, the combined PT2 contribution is −1.125 or
−0.125 MeV. Both choices give the same contact-only shift. I checked
the two curvatures by direct diagonalization. Test a signed off-shell
S–D matrix element at unequal momenta and the interference against an
independent convention.

### 2. Separate force availability from power counting · P3, P5, P6, P10

The original lines 26–28 and 528–532 put a 4NF among LO options without
distinguishing a model calculation from the paper's counting.
[Eqs. (1)–(4)](https://arxiv.org/pdf/2511.12522#page=1) allow
independent LO singlet and triplet strengths and an LO scalar 3NF. The
[four-body study](https://arxiv.org/pdf/2511.12522#page=4) introduces a
4NF at NLO. Keep the project's SU(4) reference and an optional iterated
4NF. For a PPI-inspired calculation, add the missing **separable**
singlet/triplet path, route the 4NF through the perturbation, and expose
corrections to lower-order couplings. The existing spin-local path
cannot replace that separable branch. The Gaussian cutoff requires its
own calibration. Iterating the selected NLO operators twice gives only
part of a full N²LO calculation.

### 3. Complete the projector normalization · P3, lines 316–354

The full-space formula in the plan is correct. Its spectator shortcut
omits a necessary detail. The comment at `fewbody_cg/kernels.cpp`
lines 125–126 and the derivation in `docs/kernels.md` lines 128–147
call the stored prefactor the square root of the projected amplitude.
The arithmetic in `projectPair` is correct. In the code's reduced
overlap convention, with $r=b-1$, each side contributes
$A_B/(2\kappa_b)^{3r/4}$. This absorbs the internal determinant. For
$b=A=2,\ \kappa=2, B_k=1,B_l=3$ in common width units, the reduced
kernel is 0.13770607. Literal square roots give 1.04959449. Preserve
the kernel arithmetic and correct the explanation when generalizing it.

I compared the full and spectator formulas to a direct joint Gaussian
integral with independent incoming and outgoing internal coordinates.
For 120 cases across A=2…6 and b=2…min(A,4), the maximum scalar relative
error was 5.4×10⁻¹⁵. The maximum absolute error in the linear
contraction divided by the scalar kernel was 1.7×10⁻¹⁵ or less in the
test units. This checks the equations, without claiming production
3NF/4NF tests.

### 4. Specify the momentum measure and projection · P4, lines 366–453

The note's partial transform is normalized in Jacobi wave number
$k=\sqrt{2}p$. In a physical $p^2dp$ radial measure the wave function
needs $2^{3/4}$ per transformed side. Direct radial quadrature on two
normalized Gaussians gave norms 0.35355339 with the argument changed
alone and 1.00000000 with the factor. The producer's normalization,
partial-wave phases, quadrature weighting and regulator status remain
unknown.

The old C++ kernel mirrors a triangle and projects one ket for a
symmetric operator sum. A single labeled pair, a rectangular
transition, and a spin-changing block require explicit projection
rules. Compare both orders of a rectangular block and a small full
two-sided permutation sum before using a shortcut. Adding a D-wave
source also requires the overlap, kinetic, trap and LO force matrices
**within** that response sector.

### 5. Make the PT benchmark well defined · P6 and P8, lines 539–601, 692–711

The projected equations in the original plan are valid with an
eigenstate of the specified LO problem. A converged linear solve alone
does not establish stationarity of a separately optimized reference or
completeness of the first-order response. Freeze the same retained
space for spectral sums and finite differences, then vary reference and
response spaces independently to assess truncation. Preserve the
canonical transformation and its index maps in P1. The Python solver
currently discards them.

A three-state check makes the distinction explicit. Take energies
(0,2,4), couplings from the ground state (1,2) and a direct second-order
term 0.25, all in MeV. The complete result is −1.25 MeV. Retaining only
the 2 MeV excitation gives −0.25 MeV, even with zero residual in that
restricted response space. Direct diagonalization at λ=±0.0002
reproduced both curvatures. The revised plan also gives a
nonstationary-reference test and a basis-selection rule for the
Hylleraas functional. The predicted gain agreed with fresh solves on
120 complex positive-definite examples to within 6.1×10⁻¹⁵ in absolute
value.

## Findings that affect the port or its tests

| Location in original | Finding and action |
|---|---|
| P0–P1, 220–272 | Freeze complete basis inputs for the reference rows, including selected core indices and the full alpha reference. Changing the deuteron seed 233→234 alone moved the matter radius by 4.66×10⁻⁶ fm. Triton 513→514 changed the retained rank from 92 to 85. Test native sampling separately. |
| P0, 220–222 | The deuteron recipe in `examples/README.md` reads and appends to the same file. Collect the five runs separately, retaining the first data row exactly once. Never modify the reference CSVs to reproduce them. |
| P1, 245–272 | `compact_basis` emits nine seeds for A=2–4 even at a request of one, while `Level.shapes` reports one. The A=5 compact family emits at least 30. Freeze actual lengths and handle a count correction separately. The existing `alpha_subset` already uses energy feedback for a fixed pool. |
| P1–P2, 255–309 | At 20,000 shapes the old eight-slot buffer alone costs 25.6 GB. Its signed 32-bit flat index in `kernels.cpp` lines 309–310 first overflows at 16,385 shapes on this platform. The 15 MB sweep target does not cap the full spectator allocation. Use checked sizes and an explicit memory preflight before scaling. |
| P5, 463–470 and P7, 610–626 | The unescaped bra–ket bars break a Markdown table. The Gaussian expansion also needs radial polynomial powers to represent the S-wave derivative contact exactly. Never divide by zero when unweighting a grid at p=0. |
| P2, P4–P8, 772–798 | Dense PT tests need only a retained LO state and rectangular blocks. They can start before Krylov work, an external NN file or optimized OPE. Reserve SVM and low-rank acceleration for a tested reference problem. |

## Baseline verification

I matched all extracted files byte-for-byte against the uploaded ZIP.
The source snapshot contains 48 equation labels, 35 cited from
code/tests and 13 proposed extension labels. All code citations resolve.
The plan's named equation labels also resolve.

I ran the 15 tests twice, in separate processes with OpenMP enabled and
disabled. Both passed. I regenerated all 48 rows using the 14
independent CLI invocations in `examples/README.md`, capturing each CSV
stream and checking headers, row order, field values and empty cells. I
skipped the unsafe shell concatenation. Maximum absolute differences
are shown below.

| Reference | Rows | Energy (MeV) | Radius (fm) | Other differences |
|---|---:|---:|---:|---|
| deuteron.csv | 6 | 1.66×10⁻⁹ | 2.93×10⁻⁷ | None |
| charge_radii.csv | 6 | 2.13×10⁻¹⁴ | 8.02×10⁻¹⁴ | Spin-local triton rank 368 vs 370 |
| a6_convergence.csv | 36 | 1.22×10⁻⁸ | 1.83×10⁻⁹ | None |

All energy and radius differences pass the existing 10⁻⁶ bounds. The
single rank discrepancy is the case documented in `docs/testing.md`. In
a repeat of the triton overlap diagonalization, eigenvalues 368, 369
and 370 were 1.0632, 0.9566 and 0.9531 times the cutoff. The spectra of
the original rank-370 run were unavailable, so the cause of the
difference remains unverified. Do not waive rank checks for unrelated
cases.

This checks the Python/C++ baseline on Linux, Python 3.12.16, NumPy
2.3.5, SciPy 1.17.0, GCC 14.2.0, with four OpenMP threads and one
OpenBLAS thread for the CSVs. The separate NN producer, native port and
future operators were unavailable for end-to-end testing.

## Reviewed identifiers

- Source ZIP SHA-256 `d0e66b611a0f3319dcfc4db8b8000a760eaf20d4c0a4b71dc02e32253dd5f72e`
- Original plan SHA-256 `3e792039052cf6e69075f5ca950ab94d440862137cb3507c0d9a006300464344`
