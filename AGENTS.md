# Project instructions

## Workflow

- The agent leaves changes in the local working tree, unstaged, for the
  maintainer to review and manage.
- Do not run `git add`, `git commit`, or `git push` unless the user explicitly
  requests that specific action. Passing checks does not authorize these actions.
- Commit messages follow `docs/codestyle.md`: subject ending with the record
  ID, a short prose paragraph, and a `docs/worklog.md` pointer.
- Run the applicable checks in `docs/codestyle.md` and report the results.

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
  convention) and keep the `gausscode/` include prefix.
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
