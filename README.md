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
compiler selected through **CXX** also enables OpenMP. Set
**FEWBODY_CG_FLAGS** (or **FEWBODY_CG_NATIVE=1** to pass `-march=native`)
to give the compiler host-CPU instructions; such builds differ from the
portable default at rounding level. The spin-dependent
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

For ²H, ³H and ⁴He, **--shapes**, **--seed** and **--overlap-tolerance**
control the shapes and the linear-dependence filter. The default overlap
tolerance is 1e-8: the relative threshold on the eigenvalues of the
normalized overlap (`cutoff` is reserved for physics cutoffs). The defaults
are 160 (²H), 320 (³H) and 620 (⁴He) shapes for the SU(4) solver, and 320
and 420 for the spin-local ³H and ⁴He. The deuteron's spin-local channels use the same 160 shapes and seed
233, each with the width scale of its own central strength.

The alpha width construction, the neutron–alpha relative-width grid, the
trapped \(A=6\) basis and the convergence studies are described in
[`docs/solver.md`](docs/solver.md).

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

## Native build (P1)

A C++17 library and CLI (plan `docs/archive/CG_CPP_Plan.md`, phases P0/P1)
reproduce the dense deuteron, triton, alpha (SU(4) and spin-local), n-alpha
and a6 calculations on saved basis fixtures. It links LAPACKE/CBLAS
(MacPorts `lapack +openblas` on macOS, `-llapacke -lopenblas` on Linux) and
compiles `fewbody_cg/kernels.cpp` unchanged.

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --parallel
    ctest --test-dir build --output-on-failure -LE heavy
    ctest --test-dir build -L heavy --output-on-failure
    build/gausscode deuteron --basis build/fixtures/deuteron_separable.txt --profile
    build/gausscode a6 --basis build/fixtures/a6_default.txt --profile

Subcommands: `deuteron`, `triton`, `alpha`, `n-alpha` (with
`--channel S|P|both`) and `a6`; options `--basis FILE`, `--omega0 MW ...`,
`--levels N`, `--overlap-tolerance T`, `--term b,kappa,g[,order]` (repeatable
many-body Gaussian separable projector terms for the SU(4) path),
`--csv PATH`, `--record PATH` (write the run record: basis and force
hashes, traps, solver options, status), `--profile`. The solve checks a
memory preflight (`--max-memory-gb`, default 75% of RAM) and optionally
uses restarted Lanczos (`--eigen lanczos`, with `--lanczos-tol` and
`--lanczos-restarts`; the dense `dsyevr` subset solve is the default and
faster at current ranks). The default CTest set takes about 40 s; the
heavy scan fixtures (A=6 at 902 and 1102 shapes, default n-alpha) run
under the CTest label `heavy` (~2.5 min).

### Job files and physical constants

Both front-ends read the same job-file format as fdv2 (`key = value`,
`#` comments, `&` line continuation, last occurrence wins, unknown keys
kept):

    python -m fewbody_cg job triton.job [key=value ...]
    build/gausscode job triton.job [key=value ...]

Every `key=value` token on the command line overrides the job, the first
bare token is the job file and with none the job is read from stdin.
Precedence: command line, job file, fixture (native: `traps`, `levels`,
`overlap_tolerance`, `channel`), built-in default. Native keys are
`system`, `basis` (required), `omega0`, `levels`, `channel`,
`overlap_tolerance`, `term`, `eigensolver`, `lanczos_tol`,
`lanczos_restarts`, `max_memory_gb`, `csv`, `record`, `profile`;
Python-only keys are `force`, `range`, `strength`, `spin_strength`,
`shapes`, `seed`, `alpha_shapes`, `core_shapes`, `compact_shapes`,
`relative_widths`, `threads`, `trap_function` (a key the other front-end
owns warns); shared constant keys are `hbarC`, `mN` (alias `massN`),
`mpi` (alias `massPi`), `gA`, `fpi`, `massP`, `r_proton`, `r2_neutron`.

The constants (`fewbody_cg/physconst.py`, `cpp/include/gausscode/PhysConst.h`)
are passed explicitly and recorded in the run record and the fixture
manifest. The fdv2 values are `hbarC = 197.3269804` MeV fm, `mN = 939.0`
MeV, `mpi = 138.03` MeV, `gA = 1.29`, `fpi = 92.4` MeV; `K = hbarC^2/mN
= 41.4674518` MeV fm^2 is derived. `massP = 938.27208943` MeV and the
proton and neutron charge radii are gausscode-only inputs of the
one-body charge radius. `-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2` adds the
CTest `TestPhysConstFdv2`, which checks the baselines and job parsing
against fdv2's `PhysConst` and `JobFile` (built with the system `g++` on
Linux, the MacPorts `g++` on macOS, or `-DGAUSSCODE_FDV2_CXX=...`, since
fdv2's `libnn2b.a` uses libstdc++).

Native NN partial-wave potentials (P4a): `--nn-table PATH` (job key
`nn_table`) attaches an fdv2/nn2b table in the `gausscode-nn-table v1`
format (raw Y-projected pair kernel in MeV fm^3 with p in fm^-1; the
adapter applies `p_fm = p_MeV/197.3269804`, `V = (2 pi)^3/m_N V_nn2b`
and never reapplies the regulator). The SU(4) L=0 path contracts the
3S1 S-S block, the spin-local path the 1S0 and 3S1 S-S blocks with the
pair spin-isospin projectors; S-D and D-D mixing is imported and
validated but needs the P4b orbital space. With
`-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2` the build also produces
`ExportNN` (`ExportNN <preset> <order> <Lambda_mesh_MeV> <n> <nTail>
<out>`, or `--eval` at single momenta) and the producer test
`TestNNProducer`; committed reference tables are in
`cpp/tests/fixtures/nn/` (mmwly_600 LO/NLO/N2LO and an OPE-only LO
table on 24 nodes).

Options: `-DGAUSSCODE_OPENMP=ON|OFF` (default ON; libomp on macOS) and
`-DGAUSSCODE_NATIVE=ON` (`-march=native`). Native basis generation is
deferred (P8): bases are replayed from text fixtures written by
`scripts/export_basis.py` (schema v3 in `cpp/include/gausscode/Fixture.h`).
The CTest `ExportFixtures` test generates the default fixture set (deuteron,
triton/alpha SU(4), reduced n-alpha, a6 default and free) with the Python
package (needs NumPy, SciPy and threadpoolctl; pass
`-DPython3_EXECUTABLE=...` when they live in a virtual environment).

## Layout

    fewbody_cg/   solver package: Python modules and the C++17 kernel
    cpp/          native C++17 library, CLI and tests (P1: replay A=2..6, spin-local)
    tests/        unittest reference checks
    examples/     committed reference CSV rows and their commands
    scripts/      check_examples.py and export_basis.py (test-only tools)
    docs/         documentation index, memos, style guide and theory note

## Documentation

- [`docs/README.md`](docs/README.md) — index of the documentation: the
  solver memo, the theory note
  ([`CG_FewBody.tex`](docs/CG_FewBody.tex) ·
  [`CG_FewBody.pdf`](docs/CG_FewBody.pdf)), coding style, testing,
  open items and the worklog.
- [`examples/README.md`](examples/README.md) — reference rows and the
  commands that produce them.
- [`docs/testing.md`](docs/testing.md) — tests, the six-body oscillator
  benchmark and the reference-data check.

Compile the note twice with `pdflatex CG_FewBody.tex` from `docs/` to
resolve references.
