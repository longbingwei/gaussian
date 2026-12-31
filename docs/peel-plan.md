# Peel plan

Status (2026-12-31): Milestones A and B are complete (R294–R298a; Milestone B
closed by R297b), and R306 retired the extended backend plus the legacy C++
surface into `legacy/`. Milestone C is active: analytic A=2..4 excited-state
NTE landed in R301/R302; Coulomb (O67) design remains pending; A=5 L=2/A=6
L=1/L=2 table-free orbital support is registered separately as O72.

1. **“Coulomb-ready first” changes what the first milestone is**
Milestone A should be a seam, not a feature-complete orbital solver:
* remove SVM from the default API/engine/metadata;
* make Interaction table-free and move table force/spec ownership to extended;
* keep OperatorModel/engine ports clean enough to add Coulomb as a new default operator family;
* preserve the analytic orbital primitives and a table-free ClusterOrbitalProblem extension point;
* add the default surface test.
It should not promise full A=5 L=2/A=6 L=1/L=2 support. Those need new analytic kernels — table-free scalar-quadratic/quadratic-quadratic transitions, ell=2 derivative pair, A=6 ell=1 — and are a separate feature milestone. Calling that “preservation” was the weakest part of the earlier critique.
Milestone B is the complete table/EFT/SVM link/header split, extended/legacy target separation, test migration and docs. Coulomb/O69 design can start after A without waiting for B.

2. **“Separate header dir” needs one correction**
A subdirectory under cpp/inc/gausscode/ does not by itself give physical header isolation, because cpp/inc is still on the default include path. A default source could include gausscode/extended/Momentum.h unless there is a gate.
So the choice should mean one of:
* separate include root for extended headers, not added to default targets, plus a forbidden-include gate; or
* subdir under cpp/inc plus a forbidden-include gate, accepting that isolation is convention plus a tripwire.
I would take the first: extended headers live under a separate root, extended targets add that root, default targets do not. If the directory structure must stay completely unchanged, then the second is the honest version and the gate is mandatory, not optional.

3. **What the earlier critique overweighted**
* Exact header-seam lists are implementation discovery, not plan-level blockers. The plan should state the rule and require a seam inventory in the first commit, with Cli.h → OperatorInventory.h called out as the known leak.
* Mixed-test file inventories are also implementation detail. The policy is enough: split cases, not files; keep default analytic coverage; extended gets its own suite.
* “Permanent optional backend” is only meaningful if extended has a stable API and a non-legacy consumer. Otherwise it is legacy containment with a new name. Keep the decision, but require an extended API/test milestone.
* “Preserve the orbital path” should be rewritten as “preserve the analytic primitives and define the extension point”; the L=2/L=1 features are new work.

4. **Revised blocking decisions**
1. Target graph and default-core allowlist — short table of what stays default, what moves to extended, what stays legacy-only.
2. Table force/spec ownership — core has no NNTable/table fields; extended owns the table force representation and its adapter.
3. Header include-root strategy and gate — separate root or subdir-plus-gate; decide now.
4. Build/test matrix — default-only, extended-only, legacy, portability; legacy implies extended; check-extended/check-legacy; TestNNProducer gating.
5. Coulomb-ready definition — exactly which seams must exist before Coulomb/O69 design starts, and which orbital features are explicitly deferred.
Everything else — exact test files, exact seam list, exact option names, output schema — can be settled in flight.
**Revised milestone shape**
* **A — Coulomb-ready isolation:** SVM out of default, table-free core, clean engine/operator ports, table-free orbital extension point, surface test. Ship this first.
* **B — Complete isolation:** extended/legacy target split, header separation/gate, full test migration, documentation rebaseline.
* **C — Priority features:** Coulomb and O69 design against A; A=5 L=2/A=6 L=1/L=2 as separate feature work.
This keeps the full-isolation goal, but makes the first milestone small enough to protect Coulomb/O69.
