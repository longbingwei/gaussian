# MEMO — GaussianKernel.cpp: the SU(4) Gaussian matrix-element kernel

`cpp/src/GaussianKernel.cpp` is a single translation unit with one
`extern "C"` entry point, `make_matrices`, called by `runKernel`
(`cpp/src/Kernel.cpp`) in the native solver and through `ctypes` by
`legacy/fewbody_cg/solver.py` (`legacy/fewbody_cg/backend.py`) in the
frozen Python reference. It fills one `n × n × 8` array: for each pair
of Gaussian shapes `(i, j)` and each particle permutation `p` of the
ket, the weighted bilinear forms of the eight kernel slots. Formulas are
in `CG_FewBody.tex` and cited by `[eq:...]` label; the buffer contract
is repeated at the top of the file. Sections follow the loop nest.

## 1. Framework (O10–O14 overview)

### What one call computes

For primitive \(G_B(X)=\exp[-\tfrac12\tr(X^TBX)]\) ([eq:primitive]) and
its \(L=1\) partner \(g_{B,v}=v^TX_zG_B\), entry `out[i][j][k]` is

    sum_p w_p <bra i | O_k | ket (j, p)>,   common (2*pi)^(3d/2) dropped,

with the bra the unpermuted primitive `i` and the ket the permuted
primitive `j` rotated by `O_p^T B O_p` ([eq:permutation-action]). Only
one relative permutation sum is used because the operators commute
with the spatial projector; the weights are inversion-symmetric, so
`O_p` and `O_p^T` give the same sum.

| slot | block | `O_k` | stored value | restored by caller |
|---:|---|---|---|---|
| 0 | L=0 | `1` | `N` = overlap | norm matrix |
| 1 | L=0 | `T_int/K` | `N t` | `K * slot` |
| 2 | L=0 | `(1/g) sum_{i<j} V_ij` | pair sum | `g * slot` |
| 3 | L=0 | `rho^2` | `N s` | as is |
| 4 | L=1 | `1` with the linear factors | `N q` | only d=4 |
| 5 | L=1 | `T_int/K` | (see O13) | only d=4 |
| 6 | L=1 | `(1/g) sum V_ij` | (see O13) | only d=4 |
| 7 | L=1 | `rho^2` | (see O13) | only d=4 |

Every slot includes the overlap `N`; the L=1 group is filled only at
`d = 4` (A=5). `spatial_operators(data, ell, force, overlap_tolerance)` picks
`data[4*ell : 4*ell+4]` and restores units.

### Layers

    make_matrices(d, count, offsets, widths, vectors, weights,
                  frames, R, separable, out)
      dispatch: if (d == k) compute<k>(...)             k = 1..5, compile-time d
    compute<d>
      [separable] projected[entry][pair] = projectPair(...)  (parallel)
      block sweep j0 over ket rows
        parallel for i = j0..count-1 (dynamic, 1)
          bra: a = widths[offsets[i]], u = vectors[offsets[i]]
          for j = j0..min(i, j1-1)
            for p = offsets[j]..offsets[j+1]-1        ket entry (rotated)
              sum = a + widths[p]; invert -> C, det
              slots 0, 1, 3 from N, t, s; [d=4] slots 4, 5, 7
              for k < npair: slot 2 (and [d=4] slot 6) from the pair branch
            mirror sums[0..7] into out[i][j] and out[j][i]

| helper | role |
|---|---|
| `multiply<d>`, `dot<d>` | the only linear algebra primitives; `std::array`, no BLAS |
| `invert<d>` | LDLᵀ of a d×d positive-definite matrix: returns det, writes C |
| `positiveDeterminant<d>` | LDLᵀ determinant for the 4×4 spectator sum at d=5 |
| `SpectatorGaussian<d>` | post-projection state: width (d-1)², direction (d-1), prefactor |
| `projectPair<d>` | one-sided separable projection ([eq:pair]) |
| `addPair<d>` | two-sided separable pair element, scalar and L=1 ([eq:pair], [eq:linear]) |

### Storage and conventions

- `offsets[n+1]`: ket `j` owns entries `offsets[j]..offsets[j+1]-1`.
  Entry 0 of each list is the identity permutation (the bra); at A=6
  valence-exchange shapes keep 360 entries with summed weights
  ([eq:valence-exchange], Sec. 6).
- `shapes[entries][d][d]`, `vectors[entries][d]` are the rotated ket
  widths `O_p^T B O_p` and directions `O_p^T v`; `weights[entries]` is
  the weight of each stored entry.
- `pairFrames[npair][d][d]`: row `d-1` is `n_ij^T`; rows `0..d-2`
  span its orthogonal complement. `npair = d(d+1)/2`, pairs in
  lexicographic order. `formWidth = 4/R^2` is `kappa`.
- All matrices are written in both triangles; `out[i][j] == out[j][i]`.
- Index letters follow the kernel: `i` bra shape, `j` ket shape, `p`
  stored ket entry, `k` pair (or local slot/matrix index). The note
  uses \(i,j\) for particles and \(k,l\) for primitives; its appendix
  maps the conventions.

### Cost

`n(n+1)/2` shape pairs × (average entries per ket) evaluations, each
`O(d^3)` for the base block plus `O(npair d)` (local) or
`O(npair d)` per pair for the precomputed separable path. That is why
n=1600 (A=5, 120 perms) and A=6 (up to 720 perms) dominate.

## 2. Scalar block (O10)

Inside the ket-entry loop, after `sum = a + b`:

- `invert<d>(sum, cov)` (O10a) factorizes `M = B_i + B_{j,p}` in place
  by LDLᵀ: at step k, `det *= M[k][k]`, `reciprocal[k] = 1/M[k][k]`,
  and the Schur complement is written into the trailing block (`M[i][k]`
  holds the multiplier `L[i][k]`). The second loop solves
  `M inv = I` column by column: a forward substitution with the unit
  lower factor, then a back substitution with `reciprocal` and `L^T`.
  Return values: `det = det(M)` and `cov = C = (B_i+B_{j,p})^{-1}`.
- `overlap = weight / (det * sqrt(det))` = `w_p det^{-3/2}`, i.e. `N`
  of [eq:scalar] without the common `(2*pi)^(3d/2)`.
- `trace = sum_k cov[k][k]` then `*= 3` → `s = 3 tr C`;
  `kinetic = sum_k a[k]·(cov b[k])` then `*= 1.5` → `t = 3/2 tr(B_i C B_j)`.
  (`a[k]` is row k of the bra width; `cov b[k]` is `C B_{j,p}`.)
- Accumulate `sums[0] += overlap` (slot 0), `sums[1] += overlap *
  kinetic` (slot 1), `sums[3] += overlap * trace` (slot 3), summed over
  entries `p` with `weight != 0`.

`B_i + B_{j,p}` is positive definite because both widths are, so the
pivots are positive and no pivoting is needed. Units: `T_int/K` and
`rho^2` are dimensionless in this slot convention; `spatial_operators`
multiplies slot 1 by `K` and slot 2 by the strength `g` ([eq:H]).

## 3. Separable pair branch (O11)

### One-sided projection — `projectPair`

Called once per stored width entry and pair in the separable precompute.
With `n = frame[d-1]`, `frame` an orthonormal row basis ending in `n`
(spectator rows `e_i` first), [eq:pair] gives:

    an    = A n                          (multiply)
    q     = n^T an + kappa               (a = kappa + n^T A n)
    scale = sqrt(2 kappa) / q
    prefactor = scale * sqrt(scale)      = scale^(3/2)
              = A_B / (2 kappa)^(3/4),   A_B = (2 kappa/q)^(3/2)

For each spectator row `e_i` (`i < d-1`):

    mixed        = e_i^T A n
    direction[i] = e_i^T u - (n^T u) * mixed / q          -> v' of [eq:pair]
    width[i][j]  = e_i^T A e_j - mixed * (e_j^T A n) / q  -> B' of [eq:pair]

(each `e_j` loop runs `j <= i` and mirrors `width[j][i]`). The stored
state is a `SpectatorGaussian<d>`: `(d-1)×(d-1)` width `B'`, vector
`v'`, and the per-side reduced-overlap factor `prefactor = scale^(3/2)
= A_B/(2 kappa)^(3/4)`. It is **not** the square root of the projected
amplitude: in the reduced overlap convention (common `(2 pi)^(3d/2)`
dropped) it absorbs the internal-space determinant
(`docs/archive/audit.md` finding 3). For a general b-body projector
with `r = b-1` spectators the exponent of `2 kappa` is `3r/4`
(`f = A_B/(2 kappa)^(3r/4)`, plan P3). The pair factor itself
integrates to unity and does not appear.

### Two-sided element — `addPair`

Called for every pair `k` inside the ket-entry loop with the bra's and
ket's preprojected spectators. The matrix element is the overlap of
the two spectator Gaussians times the per-side factors `f = A_B/(2 kappa)^(3/4)`:

    M = B'_a + B'_b
    overlap = weight * pref_a * pref_b / (det(M) * sqrt(det(M)))
    scalar += overlap                                   -> slot 2
    [d=4] linear += overlap * (u^T adj(M) v) / det(M)   -> slot 6

Determinant of `M` by dimension: `d=1` empty spectator space →
determinant 1 (projection carries the whole overlap, [eq:two-body-kernels]);
`d=2` 1×1 element; `d=3` 2×2 cofactor; `d=4` explicit 2×2 cofactors
build `adj(M)` and its contraction `u^T adj(M) v`; `d=5` fills the 4×4
spectator sum and calls `positiveDeterminant<4>` (LDLᵀ without
inverse). The linear term is `overlap * (v'^T C' v'')` with
`C' = M^{-1}`, the `[eq:linear]` contraction with the spectator
inverse.

## 4. Local pair branch (O12)

No precompute is used; the local Gaussian `exp(-r_ij^2/R^2)` is a
rank-one width shift. Inside the pair loop `k`, with `n = frame[k][d-1]`
and the already computed `C = cov`:

    update = kappa / (1 + kappa * n^T C n)         (CG_FewBody [eq:local-pair])
    ratio  = update / kappa = 1 / (1 + kappa n^T C n)
    norm   = overlap * ratio * sqrt(ratio)         = overlap * ratio^(3/2)
    sums[2] += norm

`norm` is `w_p (B_i+B_{j,p}+kappa n n^T)^{-3/2}`, i.e. [eq:local-pair]
via the determinant lemma. `[d=4]` the shifted inverse
`C' = C - update (Cn)(Cn)^T` gives the P-wave contraction

    sums[6] += norm * (inner - update * (u^T C n)(v^T C n)),

with `inner = u^T C v` from the L=1 block (`cu = C u`). Unlike the
note's `4 n n^T/R^2` in the Jacobi metric, `frames[k][d-1]` is the
unit vector `n`, and `kappa = formWidth = 4/R^2`; the spin-local
module uses `roots` of norm `sqrt(2)` and correspondingly `2 * edges`.

## 5. L=1 block at A=5 (O13)

Only compiled and executed for `if constexpr (d == 4)`. With bra
direction `u = vectors[offsets[i]]` (fixed) and ket direction `v =
vectors[p]` (rotated), and `C = cov`:

    cu    = C u,  cv = C v,  inner = q = u^T C v
    sums[4] += overlap * inner
    sums[5] += overlap * (kinetic * inner + (b cu)·(a cv))
    sums[7] += overlap * (trace * inner + 2 * (cu·cv))

These are [eq:linear]: `N_{L=1} = N q`; the kinetic slot
`N [ t q + (B_j C u)^T (B_i C v) ]` with `b = B_j` (ket) and `a =
B_i` (bra); the radius slot `N [ s q + 2 u^T C^2 v ]` using `C^2`
symmetry for `(C u)·(C v)`. `kinetic` and `trace` are the scalar
`t`, `s` already computed. Slots 4–7 stay zero for all `d != 4`;
`solve_nalpha` reads the L=0 group for S and the L=1 group for P.

## 6. OpenMP layout and memory (O14)

- **Projection precompute** (separable only, `#pragma omp parallel
  for` over all stored entries `0..offsets[n]-1`): fills `projected`,
  one `SpectatorGaussian<d>` per pair per entry. Size per entry:
  `npair * sizeof(SpectatorGaussian<d>)`; `sizeof` is 104 B at d=4
  (9 + 3 + 1 doubles), 168 B at d=5 (16 + 4 + 1 doubles). Default
  A=5 space: 1600 × 120 × 10 × 104 B ≈ 200 MB; default A=6 space:
  218,880 entries (after valence-exchange reduction) × 15 × 168 B ≈
  550 MB.
- **Blocked ket-row sweep**: `blockRows = max(1, 15e6 / perKet)` with
  `perKet = (entries/count) * npair * sizeof(SpectatorGaussian<d>)`:
  120 rows at d=4, about 11 at d=5. For each block `[j0, j1)`, the
  parallel-for over bra rows `i = j0..count-1` (`schedule(dynamic, 1)`)
  visits `j ∈ [j0, min(i, j1-1)]`; the block's spectators stay in cache
  for all bra rows. Every pair `i >= j` is visited once and mirrored.
- **Why the triangle is mirrored**: the computed quantity
  `<G_i|O P|G_j>` equals `<G_j|O P|G_i>` because `O` and the symmetry
  projector `P` commute and both are Hermitian.
- **Offset lists**: `offsets[j]..offsets[j+1]-1` replaces the fixed
  `j*nperm + p` stride. At A=6 shapes invariant under the valence
  exchange `tau = (5 6)` (`O_tau^T B O_tau = B`, 208 of 408 default
  shapes) store one representative per pair with summed weight
  ([eq:valence-exchange]); general shapes keep all permutations.
  `legacy/fewbody_cg/solver.py` and `cpp/src/Symmetry.cpp` build the lists; entry 0 is the identity.
- **Memory vs compute**: the separable branch streams the projected
  spectators (memory-bound before blocking); the local and L=1
  branches are compute-bound and benefit from FMA/AVX2 through the
  opt-in `FEWBODY_CG_NATIVE=1` / `FEWBODY_CG_FLAGS`. Measured 8-thread
  defaults (i9-9980HK, 2026-12-17): n-alpha kernel 5.2 s (4.1 s
  native); a6 kernel 2.6 s (2.2 s native); serial times before
  blocking 36.6 s and 23.8 s.
- **Threads**: the legacy `backend.load_kernel` sets `OMP_NUM_THREADS` to
  `min(cpu, 8)` unless set; the CLI `--threads` writes it before the
  solve. `spatial_operators` runs under `threadpool_limits(limits=1)`
  (BLAS single-threaded for determinism; no measured eigh gain here).
- **Explicit-sector and table primitives**: `ExplicitSpin.cpp`'s
  `buildExplicitSectorMatrices` parallelizes the outer bra-shape loop
  (row-disjoint writes, later symmetrized), and `ExplicitTensor.cpp`'s
  L=1/L=2 pair-wave and tensor primitive loops parallelize their outer
  bra-shape or transition loops (R223). Each thread keeps its own
  spectral-kernel scratch buffers; serial builds ignore the pragmas.
