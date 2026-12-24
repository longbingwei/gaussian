# One-off validation scripts

Standalone Wolfram Language checks kept for reference. They are **not**
part of the CTest suite, CMake targets or `check-*` gates.

## O49: separable-Gaussian scattering length / effective range

Validates `docs/physics.tex` `eq:sep-pair-a` and `eq:sep-pair-re` for the
normalized Gaussian pair projector `eq:sep-pair-projector`
(`phi_R(r) = (2/(pi R^2))^(3/4) exp(-r^2/R^2)`, `K = hbar^2/m_N`,
`E = K k^2`, `k cot(delta_0) = -1/a + r_e k^2/2 + ...`):

```bash
wolframscript -file scripts/oneoff/sep_pair_scattering_symbolic.wl
wolframscript -file scripts/oneoff/sep_pair_scattering_numeric.wl
```

- `sep_pair_scattering_symbolic.wl` derives `a` and `r_e` symbolically from
  the momentum-space Lippmann-Schwinger T matrix of the rank-one separable
  potential (Fourier transform of `phi_R`, principal-value loop integral,
  series in `k`), and compares them with the note formulas. It checks the
  coordinate/momentum normalization, Born limit, unitary threshold
  denominator `K + g R^2`, and per-channel `g -> g_s, g_t` substitution.
- `sep_pair_scattering_numeric.wl` evaluates the principal-value loop
  integral numerically at small `k` (PV singularity subtracted), fits
  `k cot(delta_0)` to extract `a` and `r_e`, compares against the note
  formulas for the committed Set 0/1/2 pair values, a repulsive point, a
  near-unitary point, alternate `hbarC`/`mN` constants and a scaling pair;
  it also runs a coordinate-space zero-energy finite-difference check of
  the nonlocal radial equation for `a`.

Both scripts exit nonzero on any failed check and print `PASS`/`FAIL`
lines. Since R199 both formulas are cited from production code
(`cpp/inc/gausscode/SeparableScattering.h`) and are no longer in the
`docs/build_note.sh` note-only allowlist.
