"""Minimal gausscode job-file reader (discovery only, R191).

Mirrors the gausscode::JobFile conventions (cpp/inc/gausscode/JobFile.h):
`key = value` lines, `#` starts a comment anywhere on a line, blank lines
are skipped, a line ending in a whitespace-separated `&` continues on the
next line, malformed entries are skipped with a warning, and the last
occurrence of a key wins.  Unknown keys are returned unchanged so the UI
can list them; no job-key schema or physics default lives here.
"""

import sys
from pathlib import Path


def _warn(path, lineno, message):
    print(f"gausscode_ui: warning {path}:{lineno}: {message}",
          file=sys.stderr)


def read_job(path):
    """Read a job file and return its key=value entries as a dict."""
    path = Path(path)
    values = {}
    logical = ""
    pending = False
    start_line = 0
    for lineno, raw in enumerate(path.read_text().splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if not pending:
            start_line = lineno
        continuing = line.endswith("&") and (
            len(line) == 1 or line[-2].isspace())
        if continuing:
            line = line[:-1].strip()
        if logical and line:
            logical += " " + line
        elif line:
            logical = line
        if continuing:
            pending = True
            continue
        pending = False
        entry = logical
        logical = ""
        if "=" not in entry:
            _warn(path, start_line, f"ignored line (no '='): '{entry}'")
            continue
        key, value = entry.split("=", 1)
        key = key.strip()
        value = value.strip()
        if not key or not value:
            _warn(path, start_line,
                  f"ignored incomplete line: '{entry}'")
            continue
        values[key] = value
    if pending:
        _warn(path, start_line,
              f"ignored unfinished continuation: '{logical}'")
    return values
