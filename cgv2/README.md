# cgv2: clean Set 0/1/2 force-set core

Experimental CG-v2 tree implementing the compact tiered plan in
[`docs/cgv2.md`](../docs/cgv2.md). The directory and namespace are
`cgv2`; the numerical/operator backend remains the existing cgv1
`gausscode` core, while this layer owns the clean Set 0/1/2 schema and
has no cgv1 legacy `prescription`, `FittedShift`, PPI, table-driven
Stage B, or W2 code.

Current stage (F1):

- `inc/cgv2/ForceSet.h`, `src/ForceSet.cpp`
  - canonical Set 0/1/2 data model (`PairStrength`, `ManyBodyTerm`,
    `ContactTerm`, `TableTerm`, `ResolvedForceSet`)
  - force-set-only inventory parser (`gausscode operator inventory v1`
    with `force_set`, `parameter_set`, `h0_model`)
  - `vc`/`vsigma` -> singlet/triplet conversion at the parser boundary
  - `1S0`/`3S1`-only `DerivativeContact` schema validation
  - schema validation, CLI/job override semantics (`--term`,
    `--term-w1`, W1 disable flags, `--nn-table-w1`)
  - canonical ordering, pair-record and table-manifest helpers
- `tests/TestCgv2ForceSet.cpp` covers committed `examples/force-sets/`
  parsing, canonical records, overrides and schema rejections.

The scalar separable 3NF/4NF forms are implemented in cgv1; F1 only
parses the corresponding `Scalar3NF`/`Model4NF` inventory terms.
If the experimental track continues (O48, parked), the next stages are
the F2 capability matrix (`Capabilities.h/.cpp`) and F3 adapter to
`gausscode::PerturbativeSectorSpec` with oracle-parity tests.

## Build and run

```bash
cmake -S . -B build
cmake --build build --target TestCgv2ForceSet
ctest --test-dir build -R TestCgv2ForceSet --output-on-failure
```
