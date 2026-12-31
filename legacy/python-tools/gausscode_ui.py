#!/usr/bin/env python3
"""Easy launcher for the deuteron-first gausscode UI (R191, O55).

Runs `gausscode_ui` from any working directory using only the Python
standard library.  Job-relative paths resolve against the repository
root found from this script's location; native jobs are executed with the
repository root as working directory.  See
`./scripts/gausscode_ui.py --help` and scripts/gausscode_ui/__init__.py
for the full dependency chain of a deuteron job.
"""

import sys
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parent
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

from gausscode_ui.__main__ import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
