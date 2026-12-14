# Few-Body Correlated Gaussians

Full Rayleigh–Ritz diagonalization for intrinsic ²H, ³H and ⁴He,
trapped neutron–alpha \(S\) and \(P\) levels, and trapped \(A=6\)
\(L^\pi=0^+\) levels in the spatial \([42]\) sector.
The matrix elements are evaluated analytically in mass-scaled Jacobi
coordinates. Energies are in MeV and distances in fm. The Hamiltonian uses
equal nucleon masses and a two-body nuclear force.

## Install

Use Python 3.10 or newer and a C++17 compiler. From this directory run

    python -m pip install .

You can also run **python -m fewbody_cg** from this directory if NumPy,
SciPy and threadpoolctl are already installed. The first SU(4) run compiles
the C++ kernel in the user cache. On Linux, and on macOS when libomp is
found (MacPorts or Homebrew), the build uses OpenMP by default. Set
**FEWBODY_CG_OPENMP=0** for a serial build or set **CXX** to select a
compiler. On macOS without libomp the build falls back to serial; a GCC
compiler selected through **CXX** also enables OpenMP. The spin-dependent
solver uses NumPy and SciPy. Linux was used for validation.

## Run

    fewbody-cg deuteron
    fewbody-cg deuteron --force spin-local
    fewbody-cg triton
    fewbody-cg alpha --omega0 0 0.5 2 --levels 2
    fewbody-cg triton --force spin-local
    fewbody-cg alpha --force local --shapes 380
    fewbody-cg n-alpha --omega0 0.25 0.325 0.35 0.5 1 --csv spectrum.csv
    fewbody-cg n-alpha --channel P --omega0 0.125 0.25 0.45 0.6 --levels 3 --trap-function
    fewbody-cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --csv a6.csv

Each value passed to **--omega0** means \(\hbar\omega_0\) in MeV.
The nucleus defaults are free-space ground-state calculations.
The n-alpha solver defaults to both channels at 0.25, 0.35, 0.50 and 1 MeV.
It reports the intrinsic five-body energy, the four-body alpha ground
energy computed in the same trap, and their difference. The row index is
zero-based within each trap strength and orbital channel. The output also
gives the point-matter rms radius, basis size and retained overlap rank.
For untrapped calculations, Ritz levels above a breakup threshold may
represent discretized continuum states.

### Deuteron

The **deuteron** command solves the two-body \(L=0\) problem, where the
single Jacobi coordinate is the relative separation. At \(A=2\) the
spin-local force splits into two central channels reported as separate rows:
`3S1` with \(V_c+V_\sigma\) and `1S0` with \(V_c-3V_\sigma\). The SU(4)
forces give one row `0` that is degenerate in \((S,T)\). The point-proton
radius (proton relative to the center of mass) equals the matter radius,
and the charge radius adds the one-body terms with one proton and one
neutron.

The packaged forces are tuned for \(A=3,4\), so their two-body predictions
are not the physical deuteron:

| Force | Channel | Energy (MeV) | \(r_{pp}\) (fm) |
|---|---|---:|---:|
| **separable** | 0 | −0.5765 | 3.548 |
| **local** | 0 | −0.5773 | 3.550 |
| **spin-local** | 3S1 | −2.6102 | 1.972 |
| **spin-local** | 1S0 | +0.0551 | 14.891 |

The `1S0` row is a discretized continuum state above threshold. A central
Gaussian fitted to the deuteron binding energy \(E_d=-2.224566\) MeV at the
local range,

    fewbody-cg deuteron --force local --range 2.06472 --strength -42.28376

gives \(E=-2.224565\) MeV and \(r_{pp}=2.089\) fm. Fitting also the charge
radius \(r_{\rm ch}\approx2.128\) fm gives

    fewbody-cg deuteron --force local --range 1.6537 --strength -60.35

with \(E=-2.224587\) MeV and \(r_{\rm ch}=2.1278\) fm. Only a central
two-body force is included: tensor coupling, the \(D\)-state admixture and
the quadrupole moment are not modelled. Trap values work as for the other
nuclei. Reference rows for all six runs are in
[`examples/deuteron.csv`](examples/deuteron.csv).

### Charge radii for ²H, ³H and ⁴He

All three nucleus commands include **point_proton_radius_fm** and
**charge_radius_fm** for every computed level. The first column uses proton
coordinates relative to the nuclear center of mass. The spin-local triton
uses the explicit proton isospin projector. For the deuteron, the spatially
symmetric SU(4) states and the isospin-singlet alpha, the point-proton and
matter radii coincide.

The second column adds the signed one-body finite-nucleon-size and Darwin–Foldy
contributions to the mean-square point-proton radius. The input proton rms
radius is 0.84075 fm ([CODATA 2022](https://physics.nist.gov/cgi-bin/cuu/Value?rp)),
and the neutron mean-square charge radius is \(-0.1155\ {\rm fm}^2\)
([PDG 2024](https://pdg.lbl.gov/2024/listings/rpp2024-list-n.pdf)).
The Darwin–Foldy term is \(3(\hbar c)^2/[4(m_pc^2)^2]\).
The orbital spin–orbit radius term vanishes within the \(L=0\) spaces.
The calculation includes the one-body charge operator and omits two-body currents.

### Forces

| Option | Pair operator | Range (fm) | Strength (MeV) |
|---|---|---:|---:|
| **separable** | SU(4) normalized rank-one Gaussian projector | 1.77479439 | −16.95832788 |
| **local** | SU(4) multiplicative Gaussian | 2.06472 | −33.801424 |
| **spin-local** | \((V_c+V_\sigma\,\sigma_i\cdot\sigma_j)e^{-r^2/R^2}\) | 2.06472 | \(V_c=-38.814608,\ V_\sigma=-5.013184\) |

Use **--range**, **--strength**, and, for the spin-local force,
**--spin-strength** to supply parameters directly. Both SU(4) forces work in
all five solvers. The spin-local force supports the \(L=0\) triton and
alpha, where the internal spin–isospin basis is explicit, and the deuteron,
where its \(V_c+V_\sigma\) and \(V_c-3V_\sigma\) combinations act on the
symmetric spatial path. The n-alpha calculation selects the SU(4)
fundamental five-nucleon sector. Its \(P\) energy applies to both \(J=1/2\)
and \(J=3/2\).

### Basis and convergence

For ²H, ³H and ⁴He, **--shapes**, **--seed** and **--cutoff** control the
shapes and overlap truncation. The defaults are 160 (²H), 320 (³H) and 620
(⁴He) shapes for the SU(4) solver, and 320 and 420 for the spin-local ³H and
⁴He. The deuteron's spin-local channels use the same 160 shapes and seed
233, each with the width scale of its own central strength.

#### From one Gaussian to an alpha basis

A **shape** is one complete width matrix \(B^{(m)}\) for the SU(4) scalar
alpha. It defines one **primitive**, the Gaussian before spatial
symmetrization. The six pair factors in a primitive multiply each other.
The symmetrizer averages that whole product over the 24 particle
relabelings. The resulting basis function carries one Ritz coefficient.

The default alpha basis starts with a variational single-width Gaussian
and eight prescribed deformations along one pair direction. The
deformations interpolate toward the width of the separable form factor.
The other 611 shapes sample the pair weights independently for the
active pairs in each matrix. The default random seed `817` initializes
the pseudorandom sequence. Keeping the force and seed fixed while
increasing `--shapes` appends new primitives to the same sequence.

    for n in 200 400 620; do
        fewbody-cg alpha --force separable --seed 817 --shapes "$n"
    done

Compare `energy_mev` and `matter_radius_fm` along with `rank`, the
dimension retained after overlap truncation. In the reference run,
these counts gave ranks 131, 203, and 262. The ground energy lowered
by \(1.31\times10^{-6}\) MeV from 200 to 620 shapes.

Each general Gaussian already has components in multiple even HO
shells. Adding a shape adds a new mixture of those shells to the
variational space.
The mathematical note gives the precise sampling ranges, the
pair-deformation formula, and its connection to the action of the force.

#### Relative widths for neutron–alpha

The five-body default uses 620 alpha trial shapes and selects 28 of
them for cluster products. Each is paired with each of 26 relative
Gaussians. The widths are set by a logarithmic grid of energy parameters
\(h_j\), from 0.005 to 60 MeV for the default trap scan. In the
physical neutron–alpha separation the Gaussian length is
\(b_j=\sqrt{(5/4)K/h_j}\). These are basis inputs. The physical
trap energy \(h_0=\hbar\omega_0\) enters the Hamiltonian.
The \(S\)-wave product uses a scalar relative Gaussian and the
\(P\)-wave product includes a linear relative factor.

Together with 72 pair-deformed and 800 compact shapes, the cluster
products give 1600 five-body shapes by default. The Ritz solve gives
each projected trial function its own coefficient.

A smaller calculation for checking the scaled basis is

    fewbody-cg n-alpha --omega0 0.25 0.5 1 --alpha-shapes 380 --core-shapes 21 --relative-widths 26 --compact-shapes 580

Check the stability of relative levels against increases in both alpha
and five-body basis sizes and changes in the overlap cutoff. Very shallow
traps require diffuse relative Gaussians. The optional **--trap-function**
column reports the raw harmonic-trap estimate of \(k^{2L+1}\cot\delta_L\)
in \(\mathrm{fm}^{-(2L+1)}\). For free-space extraction at a fixed scattering
energy, compare levels from multiple trap strengths and control
finite-trap corrections. See the note for the formula.

### Trapped \(A=6\)

The **a6** command computes positive-parity \(L=0\) levels in the spatial
\([42]\) sector. It contains the SU(4) partners with \((S,T)=(0,1)\) and
\((1,0)\), with \(^{6}\mathrm{He}\)- and \(^{6}\mathrm{Li}\)-like quantum
numbers. The partners share one spectrum in the SU(4) Hamiltonian.
The result gives \(E_6\), the matter radius, and the relative energy
\(E_6-E_\alpha\) at the same \(\hbar\omega_0\). An alpha-plus-dimer
threshold would additionally require the trapped dimer energy.

The default trap energies are 0.5, 1, 2, and 4 MeV. The basis uses
**--core-shapes** (default 8) selected alpha shapes, **--relative-widths**
(default 5) along each of the two relative Jacobi coordinates, and
**--compact-shapes** (default 200) pair-deformed and general shapes.
Two oscillator seed shapes are added per distinct trap energy.
The alpha threshold uses the requested **--alpha-shapes** plus one
oscillator-matched shape per distinct trap energy. The six-body Gaussian
matrix assembly uses all 720 relative permutations.

Use a larger basis for a convergence check, especially for excited
oscillator levels in weak traps. For example, this scan uses 902 six-body
shapes.

    fewbody-cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 400 --csv a6_larger.csv

Increasing **--compact-shapes** to 600 in that command gives 1102
shapes. Over this scan, the 902-to-1102 enlargement shifts the ground
levels by at most 7.6 keV and the first excited levels by at most 49 keV.

For the noninteracting benchmark, set the pair strength to zero at
fixed \(\omega_0\). In single-particle orbitals centered at the trap origin
the lowest configuration is \(0s^4\,0p^2\). The four spin–isospin states
fill \(0s\), and the two \(0p\) particles carry two oscillator quanta.
The center of mass is in its ground state at this minimum, so the
quanta are all intrinsic. The five relative Jacobi oscillators give
\(E_6=(15/2+2)\hbar\omega_0\), and the same-trap alpha has
\(E_\alpha=(9/2)\hbar\omega_0\). The mathematical note derives the
connection to the projected Gaussian basis.

### Python interface

    from fewbody_cg import Interaction, solve_nucleus, solve_nalpha, solve_a6

    deuteron = solve_nucleus(2)
    channels = solve_nucleus(2, force=Interaction("spin-local"))
    triton = solve_nucleus(3)
    alpha = solve_nucleus(4, traps=(0.5,), force=Interaction("local"))
    spectrum = solve_nalpha(traps=(0.25, 0.5), channel="P", levels=3)
    six_body = solve_a6(traps=(0.5, 2.0), levels=2)

Each function returns a list of immutable `Level` records. See
[`Level`](fewbody_cg/solver.py) for the result schema used by the Python and CSV interfaces.

## Follow a calculation through the source

1. **Entry point.** `cli.main` builds an `Interaction` and calls one
   of `solve_nucleus`, `solve_nalpha`, and `solve_a6` in `solver.py`.
   The Python interface exposes the same solvers. `solve_nucleus` handles
   ²H, ³H and ⁴He; its spin-local deuteron channels are the two central
   combinations evaluated on the SU(4) spatial path.
2. **Geometry and basis.** In `model.geometry`, the \(A\) particle
   positions give \(d=A-1\) orthonormal Jacobi rows \(X=Jr\), in fm.
   The function returns `J.T` and pair unit vectors \(n_{ij}\) with
   \(\mathbf r_i-\mathbf r_j=\sqrt{2}X^Tn_{ij}\).
   The SU(4) builders in `basis.py` supply `(widths, directions)`
   of shapes `(n, d, d)` and `(n, d)`. A width \(B\) is in
   \(\mathrm{fm}^{-2}\) in \(\exp[-\mathrm{tr}(X^T B X)/2]\).
   The direction \(v\) supplies the \(L=1\) polynomial \(v^TX_z\)
   in the five-body solver. The width scale \(h/K\), with
   \(K=\hbar^2/m_N\), is a basis parameter. The retained trap \(h_0\)
   enters the Hamiltonian separately.
3. **Projection and assembly.** On the SU(4) path,
   `spatial_matrices` rotates the primitive kets and calls
   `kernels.cpp` through `backend.load_kernel`. The projector
   weights come from `symmetry.spatial_permutations`. The eight
   output slots are two groups of \((N,T/K,V/g,\rho^2)\) matrices.
   The first holds \(L=0\) and the second holds \(L=1\) for \(A=5\).
   Each slot includes the Gaussian overlap. For ²H the single width is
   scalar (\(d=1\)) and every slot has a closed form. On the spin-local
   path for ³H and ⁴He, `spin_local.build_matrices` uses dimensionless
   \(X/R\) and a four-component spin–isospin basis per width. Its matrices
   are indexed by `(width, internal component)` on both sides.
4. **Orthonormalization and trap scan.** `spatial_operators` or
   `spin_operators` restore the operator units. `canonical_matrices`
   drops nearly null projected norms, scales the overlap to unit
   diagonal, and truncates small relative overlap eigenvalues.
   It transforms all operators into the same retained orthonormal
   space. Varying the coefficients in the normalized Hamiltonian
   expectation gives \(Hc=ENc\), the same equation as in a discrete
   generator coordinate method. Here the Gaussian widths label the
   trial states. `level_grid` uses dense symmetric diagonalization
   to obtain the requested lowest levels of \(T+V+h_0^2\rho^2/(2K)\)
   in the orthonormal basis and takes radius expectations in the Ritz
   states.
5. **Cluster references and output.** `cluster_core` uses the full
   alpha basis for the same-trap reference energies. It selects a
   subset of widths for the five- or six-body trial products, whose
   coefficients are determined in the larger system's own Ritz solve.
   `with_alpha_threshold` fills the relative energies.
   `observables.py` provides the charge-radius conversion and optional
   weak-trap n-alpha inversion. `cli.write_levels` writes the records
   as CSV with the interaction parameters.

### Where to make a change

| Area | Source to start with | Validation in `tests/test_solver.py` |
|---|---|---|
| Force ranges, strengths, or pair integrals | [`model.py`](fewbody_cg/model.py), [`kernels.cpp`](fewbody_cg/kernels.cpp) | `test_vacuum_gaussian_pairs`, `test_two_body_kernels`, `test_six_body_pair_kernels` |
| Spatial or internal symmetry | [`symmetry.py`](fewbody_cg/symmetry.py), [`internal.py`](fewbody_cg/internal.py) | `test_five_body_pauli_projection`, `test_six_body_projector`, `test_local_spin_benchmarks`, `test_deuteron_spin_channels` |
| Cluster widths, trap energies, or overlap cutoff | [`basis.py`](fewbody_cg/basis.py), [`solver.py`](fewbody_cg/solver.py) | `test_nalpha_levels`, `test_free_trap_gaussian`, `test_six_body_oscillator`, `test_deuteron_benchmarks` |
| Radius operators | [`spin_local.py`](fewbody_cg/spin_local.py), [`observables.py`](fewbody_cg/observables.py) | `test_charge_radii` |

### Run the reference checks

From the package root, run the tests and the six-body oscillator benchmark.

    python -m unittest discover -s tests -v
    python -m fewbody_cg a6 --omega0 2 --strength 0 --alpha-shapes 40 --core-shapes 2 --relative-widths 3 --compact-shapes 0

The benchmark should give `energy_mev` ≈ 19, `alpha_energy_mev` ≈ 9,
and `relative_energy_mev` ≈ 10. For interacting reference data, see
[`examples/deuteron.csv`](examples/deuteron.csv),
[`examples/charge_radii.csv`](examples/charge_radii.csv) and
[`examples/a6_convergence.csv`](examples/a6_convergence.csv).

The mathematical note ties the Gaussian integrals, symmetry projectors
and overlap transform to the implementation. Compile it twice with
`pdflatex CG_FewBody.tex` from `docs/` to resolve references.
[`CG_FewBody.tex`](docs/CG_FewBody.tex) · [`CG_FewBody.pdf`](docs/CG_FewBody.pdf)
