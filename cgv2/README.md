# cgv2: clean Set 0/1/2 force-set core

Experimental CG-v2 tree implementing the compact tiered plan in
[`docs/cgv2.md`](../docs/cgv2.md). The directory and namespace are
`cgv2`; the numerical/operator backend remains the existing cgv1
`gausscode` core, while this layer owns the clean Set 0/1/2 schema and
has no cgv1 legacy `prescription`, `FittedShift`, PPI, table-driven
Stage B, or W2 code.

Current stages (F1-F2):

- `inc/cgv2/ForceSet.h`, `src/ForceSet.cpp` (F1)
  - canonical Set 0/1/2 data model (`PairStrength`, `ManyBodyTerm`,
    `ContactTerm`, `TableTerm`, `ResolvedForceSet`)
  - force-set-only inventory parser (`gausscode operator inventory v1`
    with `force_set`, `parameter_set`, `h0_model`)
  - `vc`/`vsigma` -> singlet/triplet conversion at the parser boundary
  - `1S0`/`3S1`-only `DerivativeContact` schema validation
  - schema validation, CLI/job override semantics (`--term`,
    `--term-w1`, W1 disable flags, `--nn-table-w1`)
  - canonical ordering, pair-record and table-manifest helpers
- `inc/cgv2/Capabilities.h`, `src/Capabilities.cpp` (F2)
  - `SystemContext` and per-system/mode capability validation
  - A=2..6 mode rules, required `1S0`/`3S1` contacts, A=2 many-body
    rejection and Set-1 W1 table block capability matrix
- `tests/TestCgv2ForceSet.cpp` covers committed `examples/force-sets/`
  parsing, canonical records, overrides and schema rejections.
- `tests/TestCgv2Capabilities.cpp` covers valid modes, capability
  rejections and Set-1 W1 table block rules.

The scalar separable 3NF/4NF forms are implemented in cgv1; F1 only
parses the corresponding `Scalar3NF`/`Model4NF` inventory terms. F2
validates system/mode capability without operator assembly. F3 adapter
parity to `gausscode::PerturbativeSectorSpec` is the remaining O48 work.

## Build and run

```bash
cmake -S . -B build
cmake --build build --target TestCgv2ForceSet TestCgv2Capabilities
ctest --test-dir build -R 'TestCgv2(Capabilities|ForceSet)' --output-on-failure
```
