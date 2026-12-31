# gausscode — correlated-Gaussian few-body solver (C++17)

Native C++17 library and CLI for intrinsic correlated-Gaussian
Rayleigh–Ritz calculations: the deuteron (²H), ³H, ⁴He, trapped
neutron–alpha (A=5, S and P), and trapped A=6 \(L^\pi=0^+\) levels in
the spatial \([42]\) sector. The matrix elements are evaluated
analytically in mass-scaled Jacobi coordinates. Energies are in MeV and
distances in fm; the Hamiltonian uses equal nucleon masses and two-body
nuclear forces.

The default CLI surface is the Set-0 core two-runner stack:
`build/gausscode` (high-level `profile = core` runs) and
`build/gausscode-expert` (explicit analytic terms and basis service).
The core contains the analytic Set-0 numerical kernels: dense A=2..6
SU(4), spin-local A=3,4, A=5/6 cluster primitives, many-body separable
projectors, analytic derivative pairs and native basis generation.
The former cgv1/cgv2 CLIs, extended SVM/table/EFT backend and legacy C++
tests are retired and archived under [`legacy/`](legacy/README.md) without
build targets. Text fixtures written by the frozen legacy Python
reference implementation remain the replay control and live under
[`legacy/`](legacy/README.md).

## Build

Requirements: CMake ≥ 3.20, a C++17 compiler, BLAS/LAPACK and LAPACKE
(on macOS with MacPorts: `lapack +openblas`; on Linux:
`liblapacke-dev libopenblas-dev`). CMake selects GNU `g++` when one is
available (unless `-DCMAKE_CXX_COMPILER=...` or `CXX` selects another
compiler) and enables OpenMP by default: GNU g++ uses `-fopenmp` and
libgomp, while Apple clang remains supported explicitly with libomp.
Python 3 with NumPy, SciPy and threadpoolctl is only needed for the
fixture-generation CTest bridge (`ExportFixtures`), which calls the
legacy reference script; without those dependencies the native build
and the tests that do not need generated fixtures still work.

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --parallel
    cmake --build build --target check-fast      # quick iteration subset
    cmake --build build --target check-default   # parallel default suite
    cmake --build build --target check-heavy     # heavy scans
    cmake --build build --target check-all       # complete landing gate
    cmake --build build --target check-benchmarks  # opt-in benchmark suite
    ctest --test-dir build --output-on-failure -LE "heavy|benchmark"   # serial debug
    ctest --test-dir build -L heavy --output-on-failure

`check-full` remains an alias for `check-default`. Pass `--parallel 12`
to a gate command to rebuild stale test programs in parallel; native
CTest entries run with one OpenMP thread each, while the Python fixture
generators and heavy scans keep the default environment.

Useful CMake options:

- `-DGAUSSCODE_OPENMP=ON|OFF` (default ON; GNU g++ `-fopenmp`/libgomp,
  Apple clang + libomp fallback; `-DCMAKE_CXX_COMPILER=...` or `CXX`
  overrides the default GNU g++ selection);
- `-DGAUSSCODE_NATIVE=ON` (`-march=native`, host-specific rounding);
- `-DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON` registers the slow optional
  `benchmark` CTest suite and `check-benchmarks` target for the committed
  specs under `examples/benchmarks/` (default OFF; `Benchmark4NL1` is
  self-contained with its vendored generator and matrix kernel);
- `-DGAUSSCODE_NN2B_DIR=../faddeev/fdv2` enables the opt-in fdv2
  consistency test (`TestPhysConstFdv2`); `-DGAUSSCODE_FDV2_CXX=...`
  selects the libstdc++ compiler used to link fdv2's `libnn2b.a` (system
  `g++` on Linux, MacPorts `g++` on macOS by default);
- `-DPython3_EXECUTABLE=/path/to/python` selects the interpreter used
  for the legacy fixture generator;
- `-DGAUSSCODE_CTEST_JOBS=N` sets the parallel CTest jobs for
  `check-default`, `check-heavy` and `check-all` (default 12).

The default build registers the two-runner tests (`TestTwoRunner*`) and
the retained core physics tests. The slow benchmark tests (`Benchmark*`,
label `benchmark`) are registered only with
`-DGAUSSCODE_BUILD_BENCHMARK_TESTS=ON` and run via
`cmake --build build --target check-benchmarks` or
`ctest --test-dir build -L benchmark --output-on-failure`. See
[`docs/testing.md`](docs/testing.md) for the full test inventory,
fixture protocol and validation notes.

## Run (default two-runner CLI)

The default build produces two runners: `build/gausscode` (high-level
Set-0 core profile) and `build/gausscode-expert` (explicit analytic
terms and basis service). Both use the shared metadata parser, operator
model and engine stack:

    build/gausscode capabilities \
        --inventory examples/force-sets/set0/set0-core.inv \
        --basis examples/force-sets/toy-bases/triton.txt
    build/gausscode run \
        --basis examples/force-sets/toy-bases/triton.txt \
        --inventory examples/force-sets/set0/triton-core.inv \
        --system triton --force-set 0 --sector 0,1,1,1,1 --two-mt 1 \
        --omega0 0.0 --stop-at W2 --csv out.csv --record out.rec
    build/gausscode job examples/force-sets/set0/deuteron-core.job
    build/gausscode-expert basis triton --kind spin-local --family trial \
        --shapes 4 --seed 7 --range 2.0 --out triton.txt
    build/gausscode-expert solve --basis triton.txt --pair-h0=-17,2,-17,2
    build/gausscode-expert perturb --basis triton.txt --pair-h0=-17,2,-17,2 \
        --pair-w1=-12,1.7,-6,1.7 --term-w1=3,2.0,-4.0

The high-level runner currently accepts only `profile = core` Set-0
inventories (`--inventory`, `--force-set 0`) and energy-only output
(radius columns print explicit `n/a` and records carry
`radii=not-computed`; O64). Its scopes are A=2..4 analytic
(`PairSeparable`, `ManyBodyScalar` 3NF/4NF and analytic W1
`DerivativePair`) and A=5/A=6 cluster (`a5` S/P with P default; `a6`
L=0; `component` required). R301 adds `--levels N` (H0 roots reported per
case, default 1) and `--reference-level N` (0-based perturbation/NTE
reference, default 0; `0 <= reference_level < levels`) with analytic
A=2..4 excited references via NTE, H0-only companion rows, and a trailing
`reference_level` CSV column (48 columns; legacy CLI stays 47); A=5/6
cluster excited references remain deferred. Reference/response SVM and the
former extended table/EFT/legacy CLI surfaces are retired under `legacy/`.
Advanced W1/table/OPE/tensor/SD paths, Set-1/Set-2, Coulomb, cluster
excited levels and the remaining O69/O72 work are outside this default
slice (O65/O67/O69/O72). `gausscode-expert` adds explicit analytic
`solve`/`perturb` terms and `basis` generation/import. Full options,
records and the published Set-0 core examples are in
[`docs/manual.md`](docs/manual.md) ("Two-runner CLI") and
[`examples/force-sets/README.md`](examples/force-sets/README.md).

## Legacy material (retired, not built)

The old cgv1/cgv2 CLIs, extended SVM/table/EFT backend, legacy C++ tests,
Python UI and legacy runner are retired and archived under
[`legacy/`](legacy/README.md): `legacy/cpp/` (old C++ apps, cgv2,
extended sources/tests) and `legacy/python-tools/` (UI and legacy
runner). They are not built or tested. The frozen Python reference
implementation and its fixture/reference tools remain under `legacy/`.

## Legacy Python reference

The frozen Python reference implementation lives in
[`legacy/`](legacy/README.md): its package, tests, fixture/reference
tools and Python-only memos. It is run in-tree from `legacy/` or with
`PYTHONPATH=legacy`; the shared C++ kernel is owned by the new tree at
`cpp/src/GaussianKernel.cpp`. The committed reference rows in
[`examples/`](examples/README.md) are produced by the legacy Python CLI
and checked against the native solver; the legacy test suite is
`legacy/tests/` and its testing notes are in
[`legacy/docs/testing.md`](legacy/docs/testing.md).

## Layout

    cpp/inc/gausscode/   public C++ headers
    cpp/src/             C++ library implementations (kernel: GaussianKernel.cpp)
    cpp/app/             gausscode/gausscode-expert CLIs
    cpp/tests/           native CTest targets and small fixtures
    legacy/cpp/          retired legacy C++ apps/cgv2/extended archive (not built)
    legacy/python-tools/ retired Python UI and legacy runner (not built)
    legacy/fewbody_cg/   frozen Python reference package
    legacy/tests/        legacy Python unittest suite
    legacy/scripts/      fixture writer and reference-data checker
    legacy/docs/         legacy Python solver/testing notes and archived manuals
    scripts/             current Python tooling (report, fit, benchmarks, oneoff)
    examples/            committed reference CSV rows and benchmark files
    docs/                C++-first docs, theory note, register and worklog

## Documentation

- [`docs/README.md`](docs/README.md) — documentation index, reading
  order and conventions.
- [`docs/forces.md`](docs/forces.md) — force/interaction capability map
  by particle number, trap and force sets (Set 0/1/2 plus legacy paths).
- [`docs/manual.md`](docs/manual.md) — physics manual: CLI options and
  parameters per capability.
- [`legacy/README.md`](legacy/README.md) — frozen Python reference and
  retired legacy material archive.
- [`docs/physics.tex`](docs/physics.tex) — physics-only LaTeX reference:
  conventions and interaction definitions, starting with the separable
  Gaussian 2NF central/spin-spin and singlet-triplet forms, scattering
  length and effective range.
- [`docs/archive/README.md`](docs/archive/README.md) — historical plans,
  audits and superseded design records.
- [`docs/solver.md`](docs/solver.md) — C++ solver/architecture memo.
- [`docs/kernels.md`](docs/kernels.md) — `GaussianKernel.cpp` walkthrough.
- [`docs/CG_FewBody.tex`](docs/CG_FewBody.tex) — mathematical theory note
  source; code comments cite the `eq:` labels in the LaTeX notes. The
  compiled `docs/CG_FewBody.pdf` and `docs/physics.pdf` are generated
  locally by `docs/build_note.sh` and ignored by Git.
- [`docs/testing.md`](docs/testing.md) — native build, CTest and
  reference-data gates.
- [`TrineutronBenchmark.txt`](examples/benchmarks/TrineutronBenchmark.txt)
  — trapped unitary trineutron benchmark specification and reference table.
- [`TetraneutronBenchmark.txt`](examples/benchmarks/TetraneutronBenchmark.txt)
  — trapped unitary tetraneutron benchmark specification and reference table.
- [`SU4_CG_2NF_3NF_Benchmarks.txt`](examples/benchmarks/SU4_CG_2NF_3NF_Benchmarks.txt)
  — SU(4)-invariant 2NF+3NF correlated-Gaussian benchmark compilation.
- [`docs/codestyle.md`](docs/codestyle.md) — style, equation references
  and commit gates.
- [`docs/open-items.md`](docs/open-items.md) and
  [`docs/worklog.md`](docs/worklog.md) — register and dated handoffs.
- [`examples/README.md`](examples/README.md) — reference rows and their
  generating commands.
Build the notes cleanly with `docs/build_note.sh` (compiles in a
temporary directory, checks labels across both notes and updates the
local generated `docs/CG_FewBody.pdf` and `docs/physics.pdf`, which are
ignored by Git).
