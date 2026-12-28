# Project instructions

## Workflow

- Keep an active split in the local working tree while work is in progress.
- Code-related changes are committed automatically as part of their
  completed split: after each completed code/feature split, review the
  diff, run the applicable checks in `docs/codestyle.md`, and commit the
  split locally with `git add` and `git commit`. Keep commits focused and
  do not stage unrelated user files.
- A documentation-only change means a batch with no code change. Do not
  commit such a batch unless the user explicitly asks for a documentation
  commit. Documentation edits accompanying a code/feature change are
  committed with that split; documentation edits made in advance may stay
  uncommitted and be included in the next code-related commit.
- Comment-only edits in source/header files follow the documentation-only
  commit policy (no commit unless the user asks) and still require the
  native build gate in `docs/codestyle.md`.
- Do not run `git push` unless the user explicitly requests it. Passing
  checks does not authorize a push.
- Commit messages follow `docs/codestyle.md`: subject ending with the record
  ID, a short prose paragraph, and a `docs/worklog.md` pointer.
- Run the applicable checks in `docs/codestyle.md` and report the results.
  Default to `check-default` for routine validation, adding targeted
  `check-extended`/`check-legacy` checks only when those surfaces are
  touched; reserve `check-all` for full landing/reference/example
  validation when it is genuinely required.
- Whenever a CLI change is added (new subcommand, option, job key, force
  kind, inventory term or solver mode), update `docs/forces.md` (capability
  map) and `docs/manual.md` (CLI parameters) in the same change.
- Whenever an open item concerns the cgv2 experiment, mark it explicitly
  as `cgv2` in `docs/open-items.md` (prefix the item text with `cgv2`).

## Session continuity

- When resuming in a new AI window, read `docs/worklog.md`, including its
  latest dated entry, and the project register `docs/open-items.md`.
- Session records are historical snapshots. Verify the current Git and file
  state before acting; follow the user's current instructions and this file.
- Append dated handoff records and significant decisions to `docs/worklog.md`.
  Preserve earlier records; do not create a separate worklog directory.

## Code scope

- New development lives in the native C++17 tree `cpp/` (public headers in
  `cpp/inc/gausscode/`, sources in `cpp/src/`, CLI in `cpp/app/`, tests in
  `cpp/tests/`, tools in `cpp/tools/`). Keep headers under `inc/` (fdv2
  convention) and keep the `gausscode/` include prefix. Stable
  extended-backend headers live under `cpp/inc-extended/` (`gausscode/`
  prefix for the moved SVM/table/EFT surface and `gausscode/extended/` for
  extended-only seams); default core/engines/services/runners must not
  include or link that root. Legacy-only headers live under
  `legacy/cpp/inc/gausscode/` and are visible only to legacy targets.
- The cgv2 force-set layer lives in `legacy/cpp/cgv2/` (headers in
  `legacy/cpp/cgv2/inc/cgv2/`, sources in `legacy/cpp/cgv2/src/`, tests in
  `legacy/cpp/cgv2/tests/`; its CLI source is
  `legacy/cpp/app/GausscodeCgv2.cpp`, with the target defined in
  `legacy/cpp/cgv2/CMakeLists.txt`); `cpp/` remains the default
  two-runner and reusable numerical backend, and legacy native C++ lives
  under `legacy/cpp/`.
- `legacy/` is the frozen Python reference implementation (`legacy/fewbody_cg/`,
  `legacy/tests/`, `legacy/scripts/`, `legacy/docs/`). Do not add features
  there unless needed for fixture/reference generation; its Python style is
  not mechanically restyled.
- Keep test-only helpers, fixture writers and benchmark code in test files
  or standalone scripts (`legacy/scripts/export_basis.py` is the fixture
  generator until P8). Add code to production modules only when
  required by the actual calculation, not solely to support a test.

## Generated data and temporary files

- `examples/*.csv` are committed reference rows produced by the legacy CLI
  commands listed in `examples/README.md`; regenerate and compare per
  `docs/testing.md`, never hand-edit them. They are shared with the native
  `TestCli`.
- Put disposable test data outside the repository in a temporary
  directory so success and failure both clean up. Keep only small text
  logs unless the user requests the generated data.
- The legacy compiled kernel cache lives in the user cache
  (`~/.cache/fewbody_cg`, overridable with `XDG_CACHE_HOME`); never commit
  build products or LaTeX intermediates. Build the theory note with
  `docs/build_note.sh`, which uses a temporary directory and updates
  `docs/CG_FewBody.pdf`.
