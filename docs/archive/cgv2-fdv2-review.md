# CG-v2 fdv2 architecture review (R132/R134 snapshot)

Historical snapshot preserved from `docs/cgv2.md` when the CG-v2 memo was
recast as a compact tiered plan (R135). It records the external
architecture review of `../faddeev/fdv2`, not current documentation.
Current adopted/rejected lessons are summarized in `../cgv2.md`.

## Reference architecture: critical lessons from fdv2

We reviewed `../faddeev/fdv2` (`nn2b`, `nd3b`, and shared `inc/`) as an
external architecture reference. The conclusion is that fdv2 supplies
useful **pipeline and boundary patterns**, but it is not a suitable base
for the full `cgv2` vision.

### What fdv2 is

- `nn2b` is a standalone momentum-space two-nucleon partial-wave
  library:
  - `OperatorPotential` is a six-term spin/isospin operator basis;
  - `PWProjector` maps it to channel partial waves;
  - `PartialWavePotential` is the solver-facing interface consumed by
    `LippmannSchwinger`;
  - `PotCompose` provides sum/scaled/regulated/ordered wrappers;
  - `PotProvider`/`PotFamilies`/`PotPreset`/`PotResolve`/`PotBuild`
    resolve named families/presets into typed `PotInstance` data and
    materialize `OrderedPWPot` objects;
  - `TwoBodyChannel` canonicalizes coupled NN channels and antisymmetry.
- `nd3b` is a three-nucleon Faddeev scattering/bound-state code:
  - `KernelBase` and `DrivingBase` are abstract operator/rhs contributors;
  - `KernelContext` is shared read-only run context;
  - `KernelTable`, `TwoBodyTMat`, `Amplitudes`, and runners own caches,
    setup and results;
  - `LinearSystemSolver` isolates the dense-solve backend;
  - applies are stateless `const` operations with explicit ownership
    lifetimes.
- `chiral3NF` keeps force templates independent of the solver, and the
  `nn2b`/`nd3b` tests combine unit, projection, solver and pinned-output
  checks against independent references.

### Patterns to adopt

1. **Rule-driven profile/resolver/materialization separation.**
   fdv2 separates family structure (`PotFamily` rules), parameter data
   (`PotPreset`), resolved instance (`PotInstance`), and materialization
   (`makePot`), with parsing/overrides normalized once at the boundary.
   `cgv2` should use the same separation in:

   ```text
   ForceSetProfile / feature rules
       -> parsed + canonicalized ResolvedModel
           -> materialized OperatorContribution list and backend spec
   ```

   Set 3 should be a profile-rule extension of Set 2, not a new solver
   branch.

2. **Explicit raw-operator to solver-space adapter chain.**
   fdv2 does not let the solver inspect OPE/contact/regulator families:
   `OperatorPotential -> PWProjector -> PartialWavePotential` is an
   explicit representation adapter. The `cgv2` analogue is:

   ```text
   RawPrimitiveOperator
       -> BasisTransform / SymmetryAdapter
           -> SolverOperatorSpace / BlockOperator
               -> PerturbationDriver / reference solver
   ```

   This is the extension point for O(d)/O(3d) symmetry adaptation and
   generic response sectors. Wrappers must make their operation order
   explicit (for example regulator vs projection). fdv2's "regulate after
   partial-wave projection" is a proven commutation result for separable
   momentum regulators, not a generic rule for CG/symmetry projection.

3. **Composable operator wrappers.**
   `SumPWPot`, `ScaledPWPot`, `RegulatedPWPot`, `ComposedPWPot`, and
   `PotWrapper` show how contributions can be composed without baking
   families into the solver. `cgv2` should compose H0/W1/W2 operator
   contributions through explicit contribution/group wrappers rather than
   large conditional branches.

4. **Stateless operator application, shared read-only context, runner
   ownership.**
   `KernelBase`/`DrivingBase`/`KernelContext`/runners demonstrate clean
   ownership and matrix-free apply discipline. We should adopt this
   discipline for generic `BlockOperator` applies and future A=7/8
   backends, but define our own dimension-generic context and operator
   interfaces instead of copying the 3N-specific layouts.

5. **Pluggable numerical backend and standalone test boundaries.**
   `LinearSystemSolver` and the independent ingredient/solver tests are
   good precedents for pluggable linear algebra and oracle-parity tests.
   Keep `cgv2` free of legacy `OperatorInventory` code and test each
   profile/system/symmetry layer independently.

6. **Typed boundaries and explicit provenance.**
   fdv2 converts string job keys into typed values once and never reads
   job strings in solvers. `cgv2` should keep string labels only at the
   inventory/CLI boundary and use typed `OperatorFamily`, `ChannelSpec`,
   `SymmetryLabel`, `Capability` internally.

### Patterns not to adopt as the foundation

1. **Fixed A=2/A=3 structure.**
   `nn2b` is a two-body partial-wave library; `nd3b` is hardwired to 3N
   Faddeev equations, fixed Jacobi channel tables, meshes, and
   `KernelContext` layout (`nAlpha`, `NP`, `NQ`, `NX`, `alphaBar`, ...).
   Adding A=7/8 there requires new solver modules, not a system
   registration. `cgv2` needs its own dimension-generic `SystemSpec`,
   `GeometryProvider`, `ExchangeProvider`, `SpinIsospinRepresentation`,
   and backend/capability registry.

2. **Momentum-space partial waves as the primitive abstraction.**
   fdv2 is built around `PartialWave(l,s,j)`, `TwoBodyChannel` (at most
   two coupled components and fixed `V[2][2]`), and momentum-space
   projection. It has no Gaussian width matrices, coordinate-space CG
   primitives, many-body separable Gaussian projectors, or O(d)/O(3d)
   primitive adaptation. Its abstractions cannot directly carry the
   coordinate-space CG and symmetry-adapted goals.

3. **Potential EFT orders as force-set semantics.**
   `OrderedPWPot` orders `V0/V1/V2` are EFT orders within one potential
   family; they are not H0/W1/W2 placements, force-set profiles, contact
   requirements, disable policies, or provenance rules. Do not collapse
   Set 0/1/2/3 into one ordered potential table.

4. **Stringly typed channel and ingredient dispatch.**
   `PotFamily::rules` keyed by partial-wave labels and ingredient names
   works for compact NN families, but `cgv2` should use typed
   `ChannelSpec`/`OperatorFamily`/`SymmetryLabel` descriptors in the
   core, with string labels only at schema/provenance edges.

5. **Fixed dense partial-wave layouts and 3N kernel tables.**
   A=7/8 and symmetry-adapted bases need generic block/sparse/streaming
   operators, representation-aware exchange, and memory/capability
   descriptors. Borrow the clean apply/lifetime discipline, not fdv2's
   fixed channel-major layouts or C++14 static-header conventions.

### Hybrid architecture decision

Use fdv2 as a reference for **rule-driven profiles, adapter chains,
composable wrappers, stateless applies and standalone test discipline**,
combined with `cgv2`'s own **SystemSpec + BasisSpec + SymmetryProvider +
BlockOperator + backend/capability registry**:

| fdv2 pattern | cgv2 counterpart |
|---|---|
| `PotFamily`/`PotPreset`/`PotInstance`/`resolvePot`/`makePot` | `ForceSetProfile`/feature rules + typed `ResolvedModel` + materialized operator contributions |
| `OperatorPotential -> PWProjector -> PartialWavePotential` | `RawPrimitiveOperator -> SymmetryAdapter/BasisTransform -> SolverOperatorSpace/BlockOperator` |
| `SumPWPot`/`ScaledPWPot`/`RegulatedPWPot`/`PotWrapper` | explicit composition wrappers for pair/many-body/contact/table contributions and regulator/projection order |
| `OrderedPWPot` order slots | H0/W1/W2 placement-resolved operator blocks (not Set IDs) |
| `LinearSystemSolver` | pluggable dense/iterative/streaming solver backends |
| `KernelBase`/`DrivingBase`/`KernelContext`/runner | generic `BlockOperator`/`DrivingOperator`/read-only context/runner ownership discipline |
| `chiral3NF` separate force library + `nn2b` standalone boundary | `cgv2` operator-family modules with legacy implementation only as oracle/adapter |

The architectural rule is therefore: **borrow fdv2's separation of
declarative rules, typed resolution, basis adapters, composable
operators and solver boundaries; do not inherit its fixed-A
momentum-space partial-wave structures as the core of `cgv2`.**
