# CG-v2 clean force-set plan

Status: proposed / trial implementation. This plan records the
fresh-start experiment to distill the declarative Set 0/1/2 force-set
model from the current codebase into a clean module. The directory and
C++ namespace are `cgv2`; the existing `gausscode` numerical/operator
layer remains the backend until parity is demonstrated.

## Scope and boundaries

`cgv2` owns a clean declarative force-set core:

- the Set 0/1/2 data model and schema reader;
- schema validation, capability validation and canonical provenance;
- a thin adapter to `gausscode::PerturbativeSectorSpec`.

`cgv2` does **not** include or depend on the legacy prescription path:

- no `prescription = su4-study|ppi-inspired|table-driven`;
- no `FittedShift`, `OPE`, `NNSinglet`/`NNTriplet`;
- no table-driven Stage B or `--iterate-tensor`;
- no `W2`, cumulative-table pieces, or legacy placement defaults.

The existing implementation remains the numerical oracle and stays
untouched while parity is established. Existing solver kernels are reused
only through the operator/perturbation layer:

- `gausscode::PerturbativeSectorSpec`, `SectorOperatorGroup`;
- `gausscode::SeparablePairForce`;
- `gausscode::NNTable`, `gausscode::TableW1Source`, `tableCoverage`;
- explicit/cluster perturbation assembly and solve functions.

`cgv2` must not include `gausscode/OperatorInventory.h` or call
`sectorSpecFromInventory`.

All-component A=6 perturbation remains deferred (O45); this plan covers
selected-component A=5/6 support only.

## Directory and build layout

```text
cgv2/
  README.md
  CMakeLists.txt
  inc/cgv2/
    ForceSet.h          # data model, parser, schema validation, records
    Capabilities.h      # per-A/channel contact and table capability matrix
    Adapter.h           # ResolvedForceSet -> PerturbativeSectorSpec
  src/
    ForceSet.cpp
    Capabilities.cpp
    Adapter.cpp
  tests/
    TestCgv2ForceSet.cpp
```

Naming and CMake targets:

- directory: `cgv2/`
- namespace: `cgv2`
- static library: `cgv2_force_sets`
- test executable: `TestCgv2ForceSet`
- test labels: `cgv2;fast;inventory`
- root integration: `add_subdirectory(cgv2)`

No existing `cpp/` source or CLI code is modified in the first stages.

## Core data model

```cpp
namespace cgv2 {

enum class ForceSet { Set0, Set1, Set2 };
enum class H0Model { Su4Common, SeparableSingletTriplet };
enum class Placement { H0, W1 };
enum class ContactChannel { OneS0, ThreeS1, ThreeP0, SD };

struct PairStrength {
  double singlet{0.0};
  double triplet{0.0};
  double rangeFm{0.0};
};

struct PairTerm {
  std::string label;
  PairStrength value;
  std::string regulator;
  std::string source;
};

struct ManyBodyTerm {
  std::string label;
  int bodyRank{3};           // 3 or 4
  double kappaFm2{0.0};
  double strength{0.0};
  std::string regulator;
  std::string source;
};

struct ContactTerm {
  std::string label;
  ContactChannel channel;
  double strength;
  std::shared_ptr<const gausscode::NNTable> table;
  std::string regulator;
  std::string source;
};

struct TableTerm {
  std::string label;
  std::shared_ptr<const gausscode::NNTable> table;
  std::string regulator;
  std::string source;
};

struct ResolvedForceSet {
  ForceSet set;
  H0Model h0Model;
  std::string parameterSet;

  PairTerm h0Pair;                         // NNCommon or Set-2 SeparablePair
  std::optional<ManyBodyTerm> h0ThreeNf;
  std::optional<ManyBodyTerm> h0FourNf;

  PairTerm w1Pair;                         // always SeparablePair
  std::optional<ManyBodyTerm> w1ThreeNf;
  std::optional<ManyBodyTerm> w1FourNf;

  std::vector<ContactTerm> contacts;
  std::optional<TableTerm> w1Table;        // Set 1 only

  bool noW1ThreeNf{false};
  bool noW1FourNf{false};
};

}
```

Canonicalization rules:

- `vc`/`vsigma` are accepted only at the parser boundary and converted
  once to canonical singlet/triplet strengths:
  - `singlet = vc - 3*vsigma`
  - `triplet = vc + vsigma`
- Stored/resolved values are always singlet/triplet with a common range.
- Explicit zero strength is a present term; absent/disabled is different.
- Disabling W1 3NF/4NF removes the term before validation and records the
  disable state.
- Set 0/1 H0 `NNCommon` maps to equal singlet/triplet strengths.
- Set 2 H0 uses an independent `SeparablePair`.
- Every set has one independent W1 `SeparablePair`.
- Set 1 has exactly one incremental W1 table; Set 0/2 have none.

## Parser and overrides

Public entry points:

```cpp
struct ManyBodyInput {
  int bodyRank{3};
  double kappaFm2{0.0};
  double strength{0.0};
};

struct ReadOptions {
  std::optional<ForceSet> expectedSet;
  bool disableW1ThreeNf{false};
  bool disableW1FourNf{false};
  std::optional<std::string> w1TablePath;
  std::optional<std::vector<ManyBodyInput>> h0ManyBodyOverride;
  std::optional<std::vector<ManyBodyInput>> w1ManyBodyOverride;
};

ResolvedForceSet readForceSetInventory(
    const std::string& path, const ReadOptions& options = {});
```

Input format:

```text
gausscode operator inventory v1
force_set = 0|1|2
parameter_set = ID
h0_model = su4-common|separable-singlet-triplet
[pieces = incremental]

term label=... kind=... placement=H0|W1 ...
```

Only these kinds are accepted:

- `NNCommon`
- `SeparablePair`
- `Scalar3NF`
- `Model4NF`
- `DerivativeContact`
- `NNTablePotential`

Parser rules:

- `table=PATH` resolves relative to the inventory file directory using
  `readNNTable`.
- Reject with explicit messages:
  - `prescription`, `fitted`, `shifts`;
  - `FittedShift`, `OPE`, `NNSinglet`, `NNTriplet`;
  - `W2` placement and `placement=auto`;
  - `pieces = cumulative`;
  - `SeparablePair` with `strength=` or `channel=`;
  - mixed canonical and `vc`/`vsigma` pair fields;
  - unknown fields, keys or kinds.
- Apply overrides before schema validation:
  - `h0ManyBodyOverride` (`--term`) replaces H0
    `Scalar3NF`/`Model4NF`;
  - `w1ManyBodyOverride` (`--term-w1`) replaces W1
    `Scalar3NF`/`Model4NF`;
  - preserve the existing same-body-rank label when replacing an existing
    term; otherwise use canonical `3nf-h0`, `4nf-h0`, `3nf-w1`,
    `4nf-w1`;
  - reject duplicate body ranks and body ranks other than 3 or 4;
  - `disableW1ThreeNf`/`disableW1FourNf` remove the corresponding W1 term;
  - `w1TablePath` supplies or overrides the Set-1 W1 table;
  - `expectedSet` must match the file `force_set`.

## Validation layers

### 1. Schema validation

`validateForceSetSchema` is set-dependent and capability-independent:

- `parameter_set` non-empty and a single token;
- `force_set` and `h0_model` consistent:
  - Set 0/1 require `su4-common`;
  - Set 2 requires `separable-singlet-triplet`;
- unique non-empty labels without whitespace/separators;
- non-empty `regulator` and `source` provenance;
- finite strengths/ranges; pair range `> 0`; many-body `kappa_fm2 > 0`;
- Set 0/1 H0 pair equal singlet/triplet strengths;
- one W1 `SeparablePair` for every set;
- W1 3NF/4NF required unless the matching disable flag is set; a disabled
  term must be absent;
- H0 3NF/4NF optional, at most one per body rank;
- only the `1S0` and `3S1` W1 `DerivativeContact` terms are accepted in
  the predefined-set schema; duplicate channels rejected;
- contacts and tables require attached `NNTable` objects;
- Set 1 has exactly one W1 `NNTablePotential`; Set 0/2 reject it.

### 2. Capability validation

`Capabilities.h/.cpp` exposes:

```cpp
struct SystemContext {
  int particles{3};
  int orbitalL{0};
  std::string clusterChannel; // empty or "SD"
};

std::vector<ContactChannel> requiredContacts(const SystemContext&);
void validateForceSetCapabilities(
    const ResolvedForceSet&, const SystemContext&);
```

First-cut contact capability matrix:

| system / mode | required contacts | rejected |
|---|---|---|
| A=2 channel | `1S0`, `3S1` | `SD`, `3P0`; no 3NF/4NF |
| A=3,4 explicit | `1S0`, `3S1` | `3P0`, `SD` |
| A=5 S | `1S0`, `3S1` | `3P0`, `SD` |
| A=5 P | `1S0`, `3S1` | `3P0`, `SD` |
| A=5 SD response | `1S0`, `3S1` | `3P0`, `SD` |
| A=6 L0 | `1S0`, `3S1` | `3P0`, `SD` |
| A=6 SD response | `1S0`, `3S1` | `3P0`, `SD` |

All predefined sets use the same two W1 derivative contacts, `1S0` and
`3S1`, in every system/channel mode. `3P0`/`SD` contacts remain
legacy-path capabilities; Set-1 table block capabilities are separate
from these contact terms.

Set-1 W1 table block matrix:

| A / mode | allowed W1 table blocks | rejected |
|---|---|---|
| A=2 | `1S0`, `3S1` | named D/P and non-S-wave `pw:`/`scalar:` |
| A=3,4 | named `1S0`/`3S1`/`SD`/`DS`/`D3D1`/`3P0` plus valid `pw:`/`scalar:` | malformed/out-of-range blocks |
| A=5 S | `1S0`, `3S1` | higher partial waves |
| A=5 P | full linear-kernel named/pw/scalar set | malformed blocks |
| A=5 SD response | S-wave plus `SD`/`DS`/`D3D1` and L0↔L2 `scalar:`/`pw:` | `3P0`/L=1-only blocks |
| A=6 L0 | `1S0`, `3S1` | higher partial waves |
| A=6 SD response | S-wave plus `SD`/`DS`/`D3D1` and L0↔L2 `scalar:`/`pw:` | `3P0`/L=1-only blocks |

The matrix should be data-driven in `Capabilities.cpp` rather than
duplicated in CLI conditionals. Selected-component rules stay in the
driver; all-component A=6 remains deferred (O45).

## Backend adapter

```cpp
gausscode::PerturbativeSectorSpec toPerturbativeSpec(
    const ResolvedForceSet& spec, const SystemContext& context,
    gausscode::PerturbativeSectorSpec base);
```

The adapter translates the resolved model without `OperatorInventory`:

- require `base.force` to be the zero-strength `spin-local` basis force;
- set `base.force.terms` from H0 many-body terms;
- set `base.separableH0` from `spec.h0Pair`:
  - Set 0/1 common strength -> equal singlet/triplet;
  - Set 2 independent singlet/triplet;
- build W1 `SectorOperatorGroup`s:
  - `SeparablePair` -> `group.separablePair`;
  - `Scalar3NF`/`Model4NF` -> `group.manyBodyTerms`;
  - `DerivativeContact`:
    - `1S0`/`3S1` -> `pairTerms`;
    - `3P0`/`SD` are not accepted in the predefined Set 0/1/2 schema
      (legacy-only);
- set `base.tableW1` for Set 1:
  - label `table-w1`;
  - `pieces = incremental`;
  - mode-specific coverage (`tableCoverage(table, l0Only ? 1 : 0)`);
- keep term tables alive for the lifetime of the built system because
  existing `ExplicitPairTerm`/`ExplicitTensorTerm` hold raw table-block
  pointers.

The adapter should reject mismatched `context.particles` and call both
schema and capability validation before translation.

## Records and provenance

Expose helpers matching current output formats for conformance:

```cpp
struct OrderingSummary {
  std::string forceSet;
  std::string h0Model;
  std::string iterated;
  std::string w1;
  std::string w2;
  std::string threeNf;
  std::string fourNf;
  std::string iteration;
};

OrderingSummary orderingSummary(const ResolvedForceSet&);
std::string orderingRecord(const ResolvedForceSet&);
std::string pairForceRecord(const ResolvedForceSet&, Placement);
std::string inventoryTableManifest(const ResolvedForceSet&);
std::string inventoryTableHash(const ResolvedForceSet&);
```

Target formats:

```text
force_set=0; h0_model=su4-common; iterated=nn-h0;
w1=...; w2=none; 3nf=W1; 4nf=W1; iteration=W1-only
```

Pair records:

```text
common:-17.0,range:2.0
singlet:-12.0,triplet:-6.0,range:1.7
```

Set-1 table manifest contains only the designated W1 table:

```text
table-w1:<sha256>
```

Set 0/2 manifest is `none`, regardless of contact source tables attached
to inventory terms.

## Test strategy

### F1: parser, schema and records

- parse committed `examples/force-sets/set{0,1,2}/*.inv`;
- verify metadata, canonical pair values, contacts, many-body terms and
  Set-1 table label;
- verify canonical ordering records, pair records and table manifests;
- verify `--term`/`--term-w1` replacement, label preservation, disable
  flags, Set-1 table override and `expectedSet` mismatch;
- verify `vc`/`vsigma` conversion;
- reject legacy keys/kinds, W2, auto placement, cumulative pieces,
  duplicate terms/channels, invalid pair fields and bad overrides;
- accept explicit zero many-body strengths.

### F2: capabilities

- check required contact sets for every system/mode;
- reject missing/extra contacts and A=2 many-body terms;
- check Set-1 table block capability for each A/mode;
- reject malformed/out-of-coverage table blocks.

### F3: adapter and oracle parity

- build fresh `PerturbativeSectorSpec` and compare with the current
  `sectorSpecFromInventory` output for the same inventory and tiny bases:
  `separableH0`, W1 source names, `E0`/`E1`/`E2`;
- pin one A=2 channel row and one A=3/4 explicit row;
- verify Set-1 `tableW1` label/coverage;
- smoke-test A=5/6 selected-component/SD specs;
- verify component-diagonal rejection comes from the existing driver.

### F4: thin CLI/job wrapper

Only after adapter parity:

- add a minimal `cgv2` CLI/job layer under `cgv2/` if useful;
- keep legacy flags out of the fresh interface.

### F5: promotion

- freeze golden rows and example inventories;
- decide whether to promote `cgv2` or keep it as an oracle-bound
  experimental module;
- legacy implementation stays until parity and golden rows are frozen.

## Staging order

1. **F1** — `cgv2/ForceSet.*`, parser/schema/records, F1 tests.
2. **F2** — `cgv2/Capabilities.*`, contact/table capability tests.
3. **F3** — `cgv2/Adapter.*`, oracle parity and golden checks.
4. **F4** — optional thin CLI/job wrapper under `cgv2/`.
5. **F5** — freeze golden data and decide promotion/retirement.

## Current working-tree note

At the time this plan is saved, an incomplete uncommitted F1 scaffold
exists under `cgv2/` and `CMakeLists.txt` has the `add_subdirectory(cgv2)`
hook. It has not passed compilation/tests and is not part of any commit;
it should be reviewed against F1 before continuing.
