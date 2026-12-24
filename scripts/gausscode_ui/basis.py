"""Native basis fixture discovery and management (R204/R216).

Thin wrapper around the native `gausscode basis`/`basis import` commands:
discovers committed realistic bases, committed force-set example fixtures
and native-generated bases (plus optional read-only legacy CTest
fixtures), checks them, and creates/imports/refreshes native fixtures
under build/basis. No fixture parsing: only paths, sizes and SHA-256
hashes are inspected.
"""

from dataclasses import dataclass
from pathlib import Path
import os
import subprocess

from . import deps
from .deps import ROOT, UIError

SYSTEMS = ("deuteron", "triton", "alpha", "n-alpha", "a6")
REALISTIC_SYSTEMS = ("deuteron", "triton")
DEFAULT_DIR = ROOT / "build" / "basis"
COMMITTED_DIR = ROOT / "examples" / "force-sets" / "fixtures"
REALISTIC_DIR = ROOT / "examples" / "force-sets" / "bases"
LEGACY_DIRS = (
    (ROOT / "build" / "fixtures", "legacy generated",
     "ctest --test-dir build -R ExportFixtures"),
    (ROOT / "build" / "fixtures" / "heavy", "legacy generated (heavy)",
     "ctest --test-dir build -R ExportHeavyFixtures"),
)
_SYSTEM_FILES = {
    "deuteron": "deuteron.txt",
    "triton": "triton.txt",
    "alpha": "alpha.txt",
    "n-alpha": "nalpha.txt",
    "a6": "a6.txt",
}


def system_file_name(system):
    if system not in _SYSTEM_FILES:
        raise UIError(f"unsupported basis system '{system}'")
    return _SYSTEM_FILES[system]


def _resolve_path(path_arg):
    path = Path(path_arg)
    if not path.is_absolute():
        path = Path.cwd() / path
    return path


def _resolve_dir(dir_arg):
    return DEFAULT_DIR if dir_arg is None else _resolve_path(dir_arg)


def _shown_hash(digest, full_hash):
    if not digest:
        return ""
    return digest if full_hash else digest[:12] + "..."


@dataclass
class GeneratedBasis:
    path: Path
    size: int
    sha256: str
    old_sha256: str = ""
    output: str = ""


def _entry_line(role, path, full_hash=False, hash_files=True):
    size = path.stat().st_size
    line = f"{role:<22} {deps.display_path(path)}  bytes={size}"
    if hash_files:
        digest = deps.sha256_file(path)
        line += f"  sha256={_shown_hash(digest, full_hash)}"
    return line


def _native_files(directory):
    """Regular files in the managed native basis directory (any suffix)."""
    if not directory.is_dir():
        return []
    return sorted(path for path in directory.iterdir() if path.is_file())


def list_text(dir_arg=None, include_all=False, full_hash=False,
              no_hash=False):
    """Discover committed, native-generated and legacy-generated bases."""
    lines = []
    realistic = (sorted(REALISTIC_DIR.glob("*.txt"))
                 if REALISTIC_DIR.is_dir() else [])
    if not realistic:
        lines.append(
            f"# committed realistic: {deps.display_path(REALISTIC_DIR)}"
            " (missing)")
    for path in realistic:
        lines.append(_entry_line("committed realistic", path, full_hash,
                                 hash_files=not no_hash))
    committed = (sorted(COMMITTED_DIR.glob("*.txt"))
                 if COMMITTED_DIR.is_dir() else [])
    if not committed:
        lines.append(
            f"# committed examples: {deps.display_path(COMMITTED_DIR)}"
            " (missing)")
    for path in committed:
        lines.append(_entry_line("committed example", path, full_hash,
                                 hash_files=not no_hash))
    native_dir = _resolve_dir(dir_arg)
    lines.append(f"# native generated: {deps.display_path(native_dir)}")
    native = _native_files(native_dir)
    if not native:
        lines.append("  (none; use `gausscode_ui.py basis create SYSTEM`)")
    for path in native:
        lines.append(_entry_line("native generated", path, full_hash,
                                 hash_files=not no_hash))
    if include_all:
        for legacy_dir, role, hint in LEGACY_DIRS:
            lines.append(f"# {role}: {deps.display_path(legacy_dir)}")
            files = (sorted(legacy_dir.glob("*.txt"))
                     if legacy_dir.is_dir() else [])
            if not files:
                lines.append(f"  (missing; run `{hint}`)")
            for path in files:
                lines.append(_entry_line(role, path, full_hash,
                                         hash_files=not no_hash))
    return "\n".join(lines) + "\n"


def check_text(system=None, out_arg=None, dir_arg=None, binary=None):
    """Check native binary, committed realistic/example bases and an
    optional basis file."""
    if system is not None and out_arg is not None:
        raise UIError("basis check takes SYSTEM or --out, not both")
    lines = []
    ok = True
    binary_path = deps.resolve_binary(binary, "cgv1")
    if binary_path.is_file() and os.access(binary_path, os.X_OK):
        lines.append(f"binary {deps.display_path(binary_path)} [ok]")
    else:
        lines.append(f"binary {deps.display_path(binary_path)} [MISSING]")
        lines.append(f"  hint: {deps.BUILD_HINTS['cgv1']}")
        ok = False
    committed_ok = 0
    for system_name in SYSTEMS:
        path = COMMITTED_DIR / system_file_name(system_name)
        if path.is_file():
            committed_ok += 1
        else:
            lines.append(f"committed example {deps.display_path(path)} "
                         "[MISSING]")
            ok = False
    lines.append(f"committed examples {committed_ok}/{len(SYSTEMS)} ok")
    realistic_ok = 0
    for system_name in REALISTIC_SYSTEMS:
        path = REALISTIC_DIR / system_file_name(system_name)
        if path.is_file():
            realistic_ok += 1
        else:
            lines.append(f"committed realistic {deps.display_path(path)} "
                         "[MISSING]")
            ok = False
    lines.append(
        f"committed realistic {realistic_ok}/{len(REALISTIC_SYSTEMS)} ok")
    native_dir = _resolve_dir(dir_arg)
    if out_arg is not None or system is not None:
        if out_arg is not None:
            path = _resolve_path(out_arg)
        else:
            path = native_dir / system_file_name(system)
        if path.is_file():
            lines.append(_entry_line("native generated", path, full_hash=True))
            lines.append(f"basis {deps.display_path(path)} [ok]")
        else:
            lines.append(f"basis {deps.display_path(path)} [MISSING]")
            hint = (f"gausscode_ui.py basis create {system}"
                    if system is not None else
                    f"gausscode_ui.py basis create SYSTEM --out {out_arg}")
            lines.append(f"  hint: {hint}")
            ok = False
    else:
        files = _native_files(native_dir)
        if files:
            lines.append(f"native dir {deps.display_path(native_dir)} "
                         f"({len(files)} file(s)) [ok]")
        else:
            lines.append(
                f"native dir {deps.display_path(native_dir)} "
                "(missing; use `gausscode_ui.py basis create SYSTEM`)")
    return (0 if ok else 2), "\n".join(lines) + "\n"


def generate_basis(system, out_arg=None, dir_arg=None, binary=None,
                   refresh=False, native_args=(), import_mode=False):
    """Run native `gausscode basis` to create or refresh one fixture."""
    system_file_name(system)
    if out_arg is not None and dir_arg is not None:
        action = "import" if import_mode else "create/refresh"
        raise UIError(f"basis {action} takes --out or --dir, not both")
    binary_path = deps.resolve_binary(binary, "cgv1")
    if not (binary_path.is_file() and os.access(binary_path, os.X_OK)):
        raise UIError(
            f"missing gausscode binary: {deps.display_path(binary_path)}\n"
            f"  build it with: {deps.BUILD_HINTS['cgv1']}")
    if out_arg is not None:
        path = _resolve_path(out_arg)
    else:
        path = _resolve_dir(dir_arg) / system_file_name(system)
    if path.exists() and path.is_dir():
        raise UIError(f"basis output path is a directory: "
                      f"{deps.display_path(path)}")
    if path.exists() and not refresh:
        hint = ("choose a new --out path" if import_mode
                else "use `basis refresh` to overwrite")
        raise UIError(
            f"basis fixture already exists: {deps.display_path(path)} "
            f"({hint})")
    old_sha256 = deps.sha256_file(path) if path.is_file() else ""
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise UIError(f"cannot create basis directory "
                      f"{deps.display_path(path.parent)}: {exc}")
    if import_mode:
        command = [str(binary_path), "basis", "import", system,
                   "--out", str(path)]
    else:
        command = [str(binary_path), "basis", system, "--out", str(path)]
    command.extend(native_args)
    try:
        completed = subprocess.run(
            command, cwd=str(ROOT), capture_output=True, text=True)
    except OSError as exc:
        raise UIError(f"cannot run gausscode basis: {exc}")
    label = (f"gausscode basis import {system}" if import_mode
             else f"gausscode basis {system}")
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout).strip()
        message = f"{label} failed (exit {completed.returncode})"
        if detail:
            message += f": {detail}"
        raise UIError(message)
    if not path.is_file():
        raise UIError(
            f"{label} did not write {deps.display_path(path)}")
    output = "\n".join(part for part in (
        completed.stdout.strip(), completed.stderr.strip()) if part)
    return GeneratedBasis(
        path=path,
        size=path.stat().st_size,
        sha256=deps.sha256_file(path),
        old_sha256=old_sha256,
        output=output,
    )


def import_basis(system, out_arg=None, dir_arg=None, binary=None,
                 native_args=()):
    """Run native `gausscode basis import` for one fixture."""
    return generate_basis(system, out_arg=out_arg, dir_arg=dir_arg,
                          binary=binary, refresh=False,
                          native_args=native_args, import_mode=True)


def format_generated(result, refresh=False, full_hash=False):
    shown = _shown_hash(result.sha256, full_hash)
    refreshed = refresh and bool(result.old_sha256)
    action = "refreshed" if refreshed else "created"
    line = (f"{action} {deps.display_path(result.path)}  "
            f"bytes={result.size}  sha256={shown}")
    if refreshed:
        old = _shown_hash(result.old_sha256, full_hash)
        line += f"  (previous sha256={old})"
    return line + "\n"
