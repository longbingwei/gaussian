"""Deuteron-specific templates, fields and validation (R191).

Everything deuteron-specific lives here so expanding to another system
later adds a sibling module instead of rewriting the generic discovery,
run glue or rendering.  Job values start from the committed
examples/force-sets/setN/deuteron.job templates (no A=2 schema rules are
coded in Python); the form only edits individual keys.
"""

import math
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from .deps import ROOT, UIError
from .job import read_job

TEMPLATE_ROOT = ROOT / "examples" / "force-sets"
BASE_JOBS = {
    "0": TEMPLATE_ROOT / "set0" / "deuteron.job",
    "1": TEMPLATE_ROOT / "set1" / "deuteron.job",
    "2": TEMPLATE_ROOT / "set2" / "deuteron.job",
}
DEFAULT_BASIS = "examples/force-sets/fixtures/deuteron.txt"
STOP_LEVELS = ("H0", "W1", "W2")


@dataclass
class FormState:
    """Editable form values for one generated deuteron job."""

    set_number: str
    inventory: str
    basis: str
    omega0: str
    stop_at: str
    overlap_tolerance: str
    run_dir: str
    base_values: dict = field(default_factory=dict)


def default_inventory(set_number):
    return f"examples/force-sets/set{set_number}/deuteron.inv"


def base_job_path(set_number):
    if set_number not in BASE_JOBS:
        raise UIError(f"force_set must be 0, 1 or 2 (got '{set_number}')")
    return BASE_JOBS[set_number]


def base_values(set_number):
    path = base_job_path(set_number)
    if not path.is_file():
        raise UIError(f"missing deuteron template job: {path}")
    return read_job(path)


def validate_set(text):
    text = text.strip()
    if text not in ("0", "1", "2"):
        raise ValueError("set expects 0, 1 or 2")
    return text


def validate_nonempty(label, text):
    text = text.strip()
    if not text:
        raise ValueError(f"{label} must not be empty")
    return text


def validate_trap(text):
    try:
        value = float(text.strip())
    except ValueError:
        raise ValueError("trap expects a non-negative number in MeV")
    if not math.isfinite(value) or value < 0.0:
        raise ValueError("trap expects a finite non-negative number in MeV")
    return text.strip()


def validate_stop_at(text):
    value = text.strip().upper()
    if value not in STOP_LEVELS:
        raise ValueError("stop level expects H0, W1 or W2")
    return value


def validate_tolerance(text):
    text = text.strip()
    if not text:
        return ""
    try:
        value = float(text)
    except ValueError:
        raise ValueError(
            "overlap tolerance expects a positive number (empty = fixture "
            "default)")
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(
            "overlap tolerance expects a positive finite number (empty = "
            "fixture default)")
    return text


def _timestamp(now=None):
    return (now or datetime.now()).strftime("%Y%m%d-%H%M%S")


def initial_state(set_number="0", now=None):
    """Form state seeded from the committed setN deuteron template job."""
    values = base_values(set_number)
    set_num = validate_set(values.get("force_set", set_number))
    stamp = _timestamp(now)
    return FormState(
        set_number=set_num,
        inventory=values.get("inventory", default_inventory(set_num)),
        basis=values.get("basis", DEFAULT_BASIS),
        omega0=values.get("omega0", "0.5"),
        stop_at=values.get("stop_at", "W2"),
        overlap_tolerance=values.get("overlap_tolerance", ""),
        run_dir=str(ROOT / "runs" / f"set{set_num}-deuteron-{stamp}"),
        base_values=dict(values),
    )


def state_from_job(job_path, now=None):
    """Form state seeded from an existing deuteron job file."""
    path = Path(job_path)
    if not path.is_file():
        raise UIError(f"job file not found: {job_path}")
    try:
        values = read_job(path)
    except OSError as exc:
        raise UIError(f"cannot read job file {path}: {exc}")
    system = values.get("system", "")
    if not system:
        raise UIError("job has no 'system' key")
    if system != "deuteron":
        raise UIError(
            f"system '{system}' is not supported by the UI yet "
            "(deuteron first)")
    if "state" in values:
        raise UIError("job key 'state' is not supported by the UI yet")
    if "inventory" not in values:
        raise UIError(
            "interactive edits force-set deuteron jobs (a job with an "
            "'inventory' key); dense jobs are describe/run only")
    try:
        set_num = validate_set(values.get("force_set", "0"))
    except ValueError as exc:
        raise UIError(str(exc))
    stamp = _timestamp(now)
    resolved = path.resolve()
    parent = resolved.parent.name or "job"
    return FormState(
        set_number=set_num,
        inventory=values.get("inventory", default_inventory(set_num)),
        basis=values.get("basis", DEFAULT_BASIS),
        omega0=values.get("omega0", "0.5"),
        stop_at=values.get("stop_at", "W2"),
        overlap_tolerance=values.get("overlap_tolerance", ""),
        run_dir=str(ROOT / "runs" / f"{parent}-{resolved.stem}-{stamp}"),
        base_values=dict(values),
    )


def build_values(state):
    """Build job values from the base job (template or --job) plus fields."""
    if state.base_values:
        base = dict(state.base_values)
    else:
        base = base_values(state.set_number)
    values = {}
    for key, value in base.items():
        if key in ("csv", "record", "state"):
            continue
        values[key] = value
    values.setdefault("system", "deuteron")
    values.setdefault("levels", "1")
    values["force_set"] = state.set_number
    values["inventory"] = state.inventory
    values["basis"] = state.basis
    values["omega0"] = state.omega0
    values["stop_at"] = state.stop_at
    if state.overlap_tolerance:
        values["overlap_tolerance"] = state.overlap_tolerance
    else:
        values.pop("overlap_tolerance", None)
    return values


def new_values(set_number="0", inventory=None, basis=None, trap=None,
               stop_at=None, overlap_tolerance=None):
    """Build job values for `deuteron new` (only given keys are overridden)."""
    values = base_values(set_number)
    values["force_set"] = set_number
    if inventory is not None:
        values["inventory"] = inventory
    if basis is not None:
        values["basis"] = basis
    if trap is not None:
        values["omega0"] = trap
    if stop_at is not None:
        values["stop_at"] = stop_at
    if overlap_tolerance is not None:
        values["overlap_tolerance"] = overlap_tolerance
    return values


def template_path(set_number):
    return f"examples/force-sets/set{set_number}/deuteron.job"


def job_body(values):
    return "".join(f"{key} = {value}\n" for key, value in values.items())
