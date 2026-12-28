"""Job dependency discovery, path resolution and native preflight (R191).

Discovery only: read the job file (gausscode::JobFile conventions), collect
the referenced files (basis fixture, inventory, `table=` paths on inventory
lines resolved relative to the inventory directory, optional `nn_table_w1`
or cgv1 `nn_table`), resolve them against the repository root, check
existence and compute SHA-256.  No fixture, inventory or NN-table schema is
parsed here; semantic validation is delegated to
`gausscode-cgv2 job FILE --check`.

Backend rule: a job with an `inventory` key runs on `gausscode-cgv2 job`
(with the probe); a job without one is the dense `gausscode job` path
(file checks only).  Supported systems are `deuteron` (A=2) and
`triton` (A=3: 3n/3H/3He/3p).
"""

import hashlib
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .job import read_job

ROOT = Path(__file__).resolve().parents[2]
# R292: the legacy cgv1/cgv2 backends are built only with
# -DGAUSSCODE_BUILD_LEGACY_CLI=ON. The cgv1 facade keeps its historical
# program name under build/legacy/ to leave the default gausscode binary
# for the new Set-0 two-runner.
DEFAULT_CGV2_BINARY = ROOT / "build" / "cgv2" / "gausscode-cgv2"
DEFAULT_CGV1_BINARY = ROOT / "build" / "legacy" / "gausscode"
BUILD_HINTS = {
    "cgv2": ("cmake --build build --target gausscode-cgv2 "
             "(configure with -DGAUSSCODE_BUILD_LEGACY_CLI=ON)"),
    "cgv1": ("cmake --build build --target gausscode-cgv1 "
             "(configure with -DGAUSSCODE_BUILD_LEGACY_CLI=ON)"),
}
FIXTURE_HINT = "ctest --test-dir build -R ExportFixtures"
NATIVE_OVERLAP_TOLERANCE = "1e-8"
SUPPORTED_SYSTEMS = ("deuteron", "triton")
OUTPUT_KEYS = ("csv", "record", "state")


class UIError(Exception):
    """User-facing error (the CLI prints it and exits 2)."""


def sha256_file(path):
    """Return the SHA-256 hex digest of a file, or '' if unreadable."""
    digest = hashlib.sha256()
    try:
        with open(path, "rb") as stream:
            for chunk in iter(lambda: stream.read(65536), b""):
                digest.update(chunk)
    except OSError:
        return ""
    return digest.hexdigest()


def resolve_root_path(value, root=ROOT):
    """Resolve a job-file path value against the repository root."""
    path = Path(value)
    if path.is_absolute():
        return Path(os.path.normpath(str(path)))
    return Path(os.path.normpath(str(Path(root) / path)))


def display_path(path):
    """Repo-relative path for screen output; absolute when outside the repo."""
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def fixture_overlap_tolerance(path):
    """Display-only read of the fixture's overlap_tolerance line.

    This is the sole fixture-header read in the UI (for showing the
    default in the interactive form); semantic parsing/validation stays
    in native `job --check`. Missing/invalid values fall back to the
    native default 1e-8.
    """
    if not path:
        return NATIVE_OVERLAP_TOLERANCE
    try:
        text = resolve_root_path(path).read_text()
    except (OSError, UnicodeDecodeError):
        return NATIVE_OVERLAP_TOLERANCE
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "overlap_tolerance":
            try:
                value = float(parts[1])
            except ValueError:
                return NATIVE_OVERLAP_TOLERANCE
            if value > 0.0 and value < float("inf") and value == value:
                return parts[1]
            return NATIVE_OVERLAP_TOLERANCE
    return NATIVE_OVERLAP_TOLERANCE


def resolve_job_path(job_arg, cwd=None):
    """Job path lookup: as given (cwd-relative) first, then repo-root-relative."""
    path = Path(job_arg)
    if path.is_absolute():
        return path
    cwd = Path.cwd() if cwd is None else Path(cwd)
    candidate = cwd / path
    if candidate.exists():
        return candidate
    root_candidate = ROOT / path
    if root_candidate.exists() or job_arg.startswith("examples/"):
        return root_candidate
    return candidate


def resolve_binary(binary_arg, backend, cwd=None):
    """Resolve the native binary: --binary (cwd-relative) or the build default."""
    if binary_arg is None:
        return DEFAULT_CGV2_BINARY if backend == "cgv2" else DEFAULT_CGV1_BINARY
    path = Path(binary_arg)
    if not path.is_absolute():
        path = Path.cwd() / path if cwd is None else Path(cwd) / path
    return path


def query_cgv2_defaults(binary_arg, set_number, cwd=None, extra_hint=""):
    """Run `gausscode-cgv2 defaults --force-set N` and parse key = value lines."""
    binary_path = resolve_binary(binary_arg, "cgv2", cwd)
    if not (binary_path.is_file() and os.access(binary_path, os.X_OK)):
        message = (
            f"missing cgv2 binary: {display_path(binary_path)}\n"
            f"  build it with: {BUILD_HINTS['cgv2']}")
        if extra_hint:
            message += f"\n  {extra_hint}"
        raise UIError(message)
    command = [str(binary_path), "defaults", "--force-set", str(set_number)]
    try:
        completed = subprocess.run(
            command, cwd=str(ROOT), capture_output=True, text=True)
    except OSError as exc:
        raise UIError(f"cannot run cgv2 defaults: {exc}")
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout).strip()
        message = (f"cgv2 defaults --force-set {set_number} failed "
                   f"(exit {completed.returncode})")
        if detail:
            message += f": {detail}"
        raise UIError(message)
    values = {}
    for raw in completed.stdout.splitlines():
        line = raw.strip()
        if not line:
            continue
        if "=" not in line:
            raise UIError(f"cgv2 defaults output is malformed: '{line}'")
        key, value = line.split("=", 1)
        values[key.strip()] = value.strip()
    return values


@dataclass
class FileDep:
    """One file the job depends on."""

    role: str
    raw: str = ""
    path: Optional[Path] = None
    exists: bool = False
    sha256: str = ""
    hint: str = ""


@dataclass
class Problem:
    """A preflight problem: message plus an optional path."""

    message: str
    path: Optional[Path] = None

    def text(self, compact=False):
        if self.path is None:
            return self.message
        target = display_path(self.path) if compact else str(self.path)
        return f"{self.message}: {target}"


@dataclass
class JobPlan:
    """Resolved job description used by describe, run and interactive."""

    job_arg: str
    job_path: Optional[Path]
    values: dict
    system: str
    backend: str
    binary: Path
    binary_exists: bool
    build_hint: str
    deps: list = field(default_factory=list)
    problems: list = field(default_factory=list)
    probe_command: Optional[list] = None
    probe_returncode: Optional[int] = None
    probe_supported: Optional[bool] = None
    probe_stdout: str = ""
    probe_stderr: str = ""
    probe_skipped: str = ""

    @property
    def output_keys(self):
        return [key for key in OUTPUT_KEYS if key in self.values]

    @property
    def options(self):
        return [(key, value) for key, value in self.values.items()
                if key not in OUTPUT_KEYS]

    @property
    def probe_ok(self):
        return (self.probe_command is not None
                and self.probe_returncode == 0
                and self.probe_supported is True)

    @property
    def ok(self):
        if self.problems:
            return False
        if self.backend == "cgv2" and self.probe_command is not None:
            return self.probe_ok
        return True


def _file_dep(role, raw, root=ROOT, missing_hint=""):
    if not raw:
        return FileDep(role=role, raw="", path=None, exists=False,
                       hint=missing_hint)
    path = resolve_root_path(raw, root)
    exists = path.is_file()
    return FileDep(role=role, raw=raw, path=path, exists=exists,
                   sha256=sha256_file(path) if exists else "",
                   hint="" if exists else missing_hint)


def _is_capabilities_block(text):
    """True when probe stdout looks like the `job --check` block."""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return (len(lines) >= 2 and lines[0].startswith("force_set:")
            and lines[-1].startswith("capability:"))


def inventory_table_paths(inventory_path):
    """Lexically collect `table=` tokens (relative to the inventory dir)."""
    inventory_path = Path(inventory_path)
    if not inventory_path.is_file():
        return []
    tables = []
    seen = set()
    base = inventory_path.parent
    for raw in inventory_path.read_text().splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        for token in line.split():
            if not token.startswith("table="):
                continue
            value = token[len("table="):]
            if not value:
                continue
            path = Path(value)
            if not path.is_absolute():
                path = base / path
            path = Path(os.path.normpath(str(path)))
            if path not in seen:
                seen.add(path)
                tables.append((value, path))
    return tables


def build_plan(values, job_path, job_arg, binary=None, cwd=None, probe=True):
    """Build a JobPlan from job values (no file reading except hashing)."""
    system = values.get("system", "")
    if not system:
        raise UIError("job has no 'system' key")
    if system not in SUPPORTED_SYSTEMS:
        raise UIError(
            f"system '{system}' is not supported by the UI yet "
            "(supported: deuteron, triton)")
    if "state" in values:
        raise UIError("job key 'state' is not supported by the UI yet")
    backend = "cgv2" if "inventory" in values else "cgv1"
    binary_path = resolve_binary(binary, backend, cwd)
    binary_exists = binary_path.is_file() and os.access(binary_path, os.X_OK)
    build_hint = BUILD_HINTS[backend]

    deps = [
        _file_dep("basis fixture", values.get("basis", ""),
                  missing_hint=FIXTURE_HINT),
    ]
    if backend == "cgv2":
        inventory_raw = values.get("inventory", "")
        inventory_dep = _file_dep(
            "inventory", inventory_raw,
            missing_hint="job has no 'inventory' key" if not inventory_raw
            else "inventory file not found")
        deps.append(inventory_dep)
        if inventory_dep.exists:
            for raw, path in inventory_table_paths(inventory_dep.path):
                exists = path.is_file()
                deps.append(FileDep(
                    role="table", raw=raw, path=path, exists=exists,
                    sha256=sha256_file(path) if exists else "",
                    hint="" if exists else
                    "table path is relative to the inventory directory"))
        if values.get("nn_table_w1"):
            deps.append(_file_dep("w1 table override",
                                  values["nn_table_w1"],
                                  missing_hint="w1 table not found"))
    elif values.get("nn_table"):
        deps.append(_file_dep("nn table", values["nn_table"],
                              missing_hint="nn table not found"))

    problems = []
    for dep in deps:
        if not dep.exists:
            problems.append(Problem(f"missing {dep.role}", dep.path))
    if not binary_exists:
        problems.append(Problem(f"missing {backend} binary", binary_path))

    plan = JobPlan(
        job_arg=job_arg,
        job_path=Path(job_path) if job_path is not None else None,
        values=dict(values),
        system=system,
        backend=backend,
        binary=binary_path,
        binary_exists=binary_exists,
        build_hint=build_hint,
        deps=deps,
        problems=problems,
    )

    if backend == "cgv2":
        if not probe:
            plan.probe_skipped = "disabled by --no-probe"
        elif not binary_exists:
            plan.probe_skipped = "binary not built"
        elif problems:
            plan.probe_skipped = "required inputs missing"
        else:
            command = [str(binary_path), "job", str(plan.job_path), "--check"]
            env = dict(os.environ)
            env.setdefault("OPENBLAS_NUM_THREADS", "1")
            result = subprocess.run(
                command, cwd=str(ROOT), env=env, capture_output=True,
                text=True)
            plan.probe_command = command
            plan.probe_returncode = result.returncode
            plan.probe_stdout = result.stdout
            plan.probe_stderr = result.stderr
            if _is_capabilities_block(result.stdout):
                plan.probe_supported = True
            if result.returncode == 0 and not _is_capabilities_block(
                    result.stdout):
                # A binary that ignores --check (for example cgv1, which
                # runs the job instead) must never be treated as passing.
                plan.probe_supported = False
                plan.problems.append(Problem(
                    "binary does not support 'job --check' (use "
                    "gausscode-cgv2)", binary_path))
            elif result.returncode != 0:
                plan.problems.append(Problem(
                    f"cgv2 job --check failed (exit {result.returncode})"))
    else:
        plan.probe_skipped = "not available for cgv1 dense jobs"
    return plan


def inspect_job(job_arg, binary=None, probe=True, cwd=None):
    """Read a job file and build its JobPlan."""
    job_path = resolve_job_path(job_arg, cwd)
    if not job_path.is_file():
        raise UIError(f"job file not found: {job_arg}")
    try:
        values = read_job(job_path)
    except OSError as exc:
        raise UIError(f"cannot read job file {job_path}: {exc}")
    return build_plan(values, job_path, job_arg, binary=binary, cwd=cwd,
                      probe=probe)
