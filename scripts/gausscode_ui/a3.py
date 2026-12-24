"""A=3 (triton/3He) templates, fields and validation (R206/R207).

A=3 uses the committed setN/triton.job templates and setN/setN.inv
inventories. The reference sector is explicit (L=0, S=1/2|3/2,
T=1/2|3/2); Z selects the proton/neutron composition via the native
`two_mt = 2*M_T = 2*Z - A` projection (Z=1 is 3H, Z=2 is 3He).
"""

from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from . import deuteron, manybody
from .deps import ROOT, UIError, fixture_overlap_tolerance
from .job import read_job

KEY = "a3"
MANY_BODY = True
TITLE = "A=3 triton/3He"
HEADER_LABEL = "A=3"
SYSTEM = "triton"
TEMPLATE_ROOT = ROOT / "examples" / "force-sets"
BASE_JOBS = {
    "0": TEMPLATE_ROOT / "set0" / "triton.job",
    "1": TEMPLATE_ROOT / "set1" / "triton.job",
    "2": TEMPLATE_ROOT / "set2" / "triton.job",
}
DEFAULT_BASIS = "examples/force-sets/bases/triton.txt"
STOP_LEVELS = deuteron.STOP_LEVELS
TARGET_JOB_KEYS = deuteron.TARGET_JOB_KEYS
TARGET_ATTRS_COMMON = deuteron.TARGET_ATTRS_COMMON
TARGET_ATTRS_CHANNEL = deuteron.TARGET_ATTRS_CHANNEL
DEFAULT_TARGET_ATTRS_COMMON = deuteron.DEFAULT_TARGET_ATTRS_COMMON
DEFAULT_TARGET_ATTRS_CHANNEL = deuteron.DEFAULT_TARGET_ATTRS_CHANNEL
target_attrs_for_set = deuteron.target_attrs_for_set
native_default_targets = deuteron.native_default_targets
validate_set = deuteron.validate_set
validate_nonempty = deuteron.validate_nonempty
validate_trap = deuteron.validate_trap
validate_stop_at = deuteron.validate_stop_at
validate_target = deuteron.validate_target
validate_tolerance = deuteron.validate_tolerance
validate_manybody = manybody.validate_value
job_body = deuteron.job_body

EXTRA_FIELDS = [
    ("z", "Z (protons)", "z",
     "Number of protons: 1 (3H/triton) or 2 (3He/helion); maps to "
     "two_mt = 2*Z - 3"),
    ("l", "L (orbital)", "l",
     "Total orbital angular momentum L (integer); the UI currently "
     "supports L=0 only (J=S, parity +; native cgv2 accepts L=0..2 "
     "via --sector)"),
    ("s", "S (total spin)", "s",
     "Total spin S = 1/2 or 3/2 for the H0 reference sector "
     "(J=S when L=0)"),
    ("t", "T (isospin)", "t",
     "Total isospin T = 1/2 or 3/2 (default 1/2; composition is set by Z)"),
]


@dataclass
class FormState:
    """Editable form values for one generated A=3 job."""

    set_number: str
    inventory: str
    basis: str
    omega0: str
    stop_at: str
    overlap_tolerance: str
    overlap_default: str
    run_dir: str
    z: str = "1"
    l: str = "0"
    s: str = "1/2"
    t: str = "1/2"
    h0_three_nf: str = ""
    h0_four_nf: str = ""
    w1_three_nf: str = ""
    w1_four_nf: str = ""
    h0_a: str = ""
    h0_re: str = ""
    h0_range: str = ""
    h0_singlet_a: str = ""
    h0_singlet_re: str = ""
    h0_singlet_R: str = ""
    h0_triplet_a: str = ""
    h0_triplet_re: str = ""
    h0_triplet_R: str = ""
    base_values: dict = field(default_factory=dict)


def validate_z(text):
    text = str(text).strip()
    if text not in ("1", "2"):
        raise ValueError("Z expects 1 (3H) or 2 (3He)")
    return text


def validate_l(text):
    text = str(text).strip()
    try:
        value = int(text)
    except ValueError:
        raise ValueError("L expects an integer (the UI supports L=0 only)")
    if text != str(value):
        raise ValueError("L expects an integer (the UI supports L=0 only)")
    if value != 0:
        raise ValueError(
            f"L={value} is not supported by the UI yet (L=0 only; native "
            "cgv2 accepts L=0..2 via --sector)")
    return str(value)


def _validate_spin(text, label):
    text = str(text).strip()
    if text not in ("1/2", "3/2"):
        raise ValueError(f"{label} expects 1/2 or 3/2")
    return text


def validate_s(text):
    return _validate_spin(text, "S")


def validate_t(text):
    return _validate_spin(text, "T")


def extra_fields(state):
    return list(EXTRA_FIELDS) + manybody.fields(state.stop_at)


def two_mt_value(z):
    return 2 * int(z) - 3


def sector_values(state):
    l = int(state.l)
    two_s = 1 if state.s == "1/2" else 3
    two_j = two_s  # L=0 -> J=S
    two_t = 1 if state.t == "1/2" else 3
    parity = 1 if l % 2 == 0 else -1
    return l, two_s, two_j, two_t, parity


def sector_text(state):
    return ",".join(str(value) for value in sector_values(state))


def default_inventory(set_number):
    return f"examples/force-sets/set{set_number}/set{set_number}.inv"


def default_run_dir(set_number, now=None):
    """Fresh default run directory for one generated A=3 job."""
    return str(ROOT / "runs" / f"set{set_number}-triton-{_timestamp(now)}")


def base_job_path(set_number):
    if set_number not in BASE_JOBS:
        raise UIError(f"force_set must be 0, 1 or 2 (got '{set_number}')")
    return BASE_JOBS[set_number]


def base_values(set_number):
    path = base_job_path(set_number)
    if not path.is_file():
        raise UIError(f"missing A=3 template job: {path}")
    return read_job(path)


def _timestamp(now=None):
    return (now or datetime.now()).strftime("%Y%m%d-%H%M%S")


def _target_state(values):
    return {attr: values.get(key, "")
            for attr, key in TARGET_JOB_KEYS.items()}


def _sector_state(values):
    l = "0"
    s = "1/2"
    t = "1/2"
    if "sector" in values:
        parts = [part.strip() for part in values["sector"].split(",")]
        if len(parts) != 5:
            raise UIError("job key 'sector' expects L,twoS,twoJ,twoT,parity")
        try:
            il, two_s, two_j, two_t, parity = (int(p) for p in parts)
        except ValueError:
            raise UIError("job key 'sector' expects five integers")
        if il != 0:
            raise UIError(
                "A=3 interactive supports L=0 only (UI limit; native cgv2 "
                "accepts L=0..2 via --sector)")
        if two_s not in (1, 3) or two_t not in (1, 3):
            raise UIError("job sector S and T must be 1/2 or 3/2")
        if two_j != two_s or parity != 1:
            raise UIError(
                "job sector must have J=S and positive parity for L=0")
        l = str(il)
        s = "1/2" if two_s == 1 else "3/2"
        t = "1/2" if two_t == 1 else "3/2"
    z = "1"
    if "two_mt" in values:
        try:
            two_mt = int(values["two_mt"])
        except ValueError:
            raise UIError("job key 'two_mt' expects an integer")
        if two_mt == -1:
            z = "1"
        elif two_mt == 1:
            z = "2"
        else:
            raise UIError(
                "A=3 job key 'two_mt' supports -1 (Z=1) or 1 (Z=2)")
    return {"z": z, "l": l, "s": s, "t": t}


def initial_state(set_number="0", now=None):
    """Form state seeded from the committed setN triton template job."""
    values = base_values(set_number)
    set_num = validate_set(values.get("force_set", set_number))
    basis = DEFAULT_BASIS
    return FormState(
        set_number=set_num,
        inventory=values.get("inventory", default_inventory(set_num)),
        basis=basis,
        omega0=values.get("omega0", "0.0"),
        stop_at=values.get("stop_at", "H0"),
        overlap_tolerance=values.get("overlap_tolerance", ""),
        overlap_default=fixture_overlap_tolerance(basis),
        run_dir=default_run_dir(set_num, now),
        base_values=dict(values),
        **_sector_state(values),
        **_target_state(values),
    )


def state_from_job(job_path, now=None):
    """Form state seeded from an existing A=3 (triton) job file."""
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
    if system != SYSTEM:
        raise UIError(
            f"a3 interactive edits triton jobs (system = triton); "
            f"job has system '{system}'")
    if "state" in values:
        raise UIError("job key 'state' is not supported by the UI yet")
    if "inventory" not in values:
        raise UIError(
            "interactive edits force-set A=3 jobs (a job with an "
            "'inventory' key); dense jobs are describe/run only")
    try:
        set_num = validate_set(values.get("force_set", "0"))
    except ValueError as exc:
        raise UIError(str(exc))
    stamp = _timestamp(now)
    resolved = path.resolve()
    parent = resolved.parent.name or "job"
    basis = values.get("basis", DEFAULT_BASIS)
    return FormState(
        set_number=set_num,
        inventory=values.get("inventory", default_inventory(set_num)),
        basis=basis,
        omega0=values.get("omega0", "0.0"),
        stop_at=values.get("stop_at", "H0"),
        overlap_tolerance=values.get("overlap_tolerance", ""),
        overlap_default=fixture_overlap_tolerance(basis),
        run_dir=str(ROOT / "runs" / f"{parent}-{resolved.stem}-{stamp}"),
        base_values=dict(values),
        **_sector_state(values),
        **_target_state(values),
    )


def build_values(state):
    """Build A=3 job values from the base template/--job plus fields."""
    if state.base_values:
        base = dict(state.base_values)
    else:
        base = base_values(state.set_number)
    target_keys = set(TARGET_JOB_KEYS.values())
    values = {}
    for key, value in base.items():
        if key in ("csv", "record", "state") or key in target_keys:
            continue
        if key in ("sector", "two_mt"):
            continue
        values[key] = value
    values.setdefault("system", SYSTEM)
    values.setdefault("levels", "1")
    values["force_set"] = state.set_number
    values["inventory"] = state.inventory
    values["basis"] = state.basis
    values["omega0"] = state.omega0
    values["stop_at"] = state.stop_at
    values["sector"] = sector_text(state)
    values["two_mt"] = str(two_mt_value(state.z))
    if state.overlap_tolerance:
        values["overlap_tolerance"] = state.overlap_tolerance
    else:
        values.pop("overlap_tolerance", None)
    attrs = target_attrs_for_set(state.set_number)
    for attr in attrs:
        value = getattr(state, attr)
        if value:
            values[TARGET_JOB_KEYS[attr]] = value
    return manybody.apply_values(values, state)


def new_values(set_number="0", inventory=None, basis=None, trap=None,
               stop_at=None, overlap_tolerance=None, z="1", l="0", s="1/2",
               t="1/2", a=None, re=None, R=None, singlet_a=None,
               singlet_re=None, singlet_R=None, triplet_a=None,
               triplet_re=None, triplet_R=None):
    """Build job values for `a3 new` (only given keys are overridden)."""
    z = validate_z(z)
    l = validate_l(l)
    s = validate_s(s)
    t = validate_t(t)
    state = FormState(
        set_number=set_number, inventory="", basis="", omega0="", stop_at="",
        overlap_tolerance="", overlap_default="", run_dir="", z=z, l=l, s=s,
        t=t)
    values = base_values(set_number)
    values["force_set"] = set_number
    values["basis"] = DEFAULT_BASIS if basis is None else basis
    if inventory is not None:
        values["inventory"] = inventory
    if trap is not None:
        values["omega0"] = trap
    if stop_at is not None:
        values["stop_at"] = stop_at
    elif "stop_at" not in values:
        values["stop_at"] = "H0"
    if overlap_tolerance is not None:
        values["overlap_tolerance"] = overlap_tolerance
    values["sector"] = sector_text(state)
    values["two_mt"] = str(two_mt_value(z))
    overrides = {
        "pair_h0_a_fm": a, "pair_h0_re_fm": re, "pair_h0_range_fm": R,
        "pair_h0_singlet_a_fm": singlet_a,
        "pair_h0_singlet_re_fm": singlet_re,
        "pair_h0_singlet_range_fm": singlet_R,
        "pair_h0_triplet_a_fm": triplet_a,
        "pair_h0_triplet_re_fm": triplet_re,
        "pair_h0_triplet_range_fm": triplet_R,
    }
    for key, value in overrides.items():
        if value is not None:
            values[key] = value
    return values


def template_path(set_number):
    return f"examples/force-sets/set{set_number}/triton.job"
