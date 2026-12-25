"""A=3 (3n/3H/3He/3p) templates, fields and validation (R206/R207/R221).

A=3 uses the committed setN/triton.job templates and setN/setN.inv
inventories. The reference sector is explicit (L=0,1,2; S=1/2|3/2;
J=1/2,3/2,5/2,7/2; T=1/2|3/2); Z selects the proton/neutron composition
via the native `two_mt = 2*M_T = 2*Z - A` projection (Z=0,1,2,3 for
3n, 3H, 3He, 3p; Z=0 or 3 requires T=3/2).
"""

from dataclasses import dataclass, field
from datetime import datetime
from fractions import Fraction
from pathlib import Path

from . import deuteron, manybody
from .deps import ROOT, UIError, fixture_overlap_tolerance
from .job import read_job

KEY = "a3"
MANY_BODY = True
TITLE = "A=3 triton/3He/3n/3p"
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
     "Number of protons: 0 (3n), 1 (3H/triton), 2 (3He/helion) or 3 (3p); "
     "maps to two_mt = 2*Z - 3; Z=0/3 requires T=3/2"),
    ("l", "L (orbital)", "l",
     "Total orbital angular momentum L = 0, 1 or 2; parity = (-1)^L"),
    ("s", "S (total spin)", "s",
     "Total spin S = 1/2 or 3/2 for the H0 reference sector"),
    ("j", "J (total angular momentum)", "j",
     "Total angular momentum J = 1/2, 3/2, 5/2 or 7/2; changes to L/S "
     "auto-adjust J to stretched J=L+S when needed"),
    ("t", "T (isospin)", "t",
     "Total isospin T = 1/2 or 3/2 (Z=0/3 requires T=3/2; composition is "
     "set by Z)"),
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
    j: str = "1/2"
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
    if text not in ("0", "1", "2", "3"):
        raise ValueError("Z expects 0 (3n), 1 (3H), 2 (3He) or 3 (3p)")
    return text


def validate_l(text):
    text = str(text).strip()
    try:
        value = int(text)
    except ValueError:
        raise ValueError("L expects 0, 1 or 2")
    if text != str(value) or value not in (0, 1, 2):
        raise ValueError("L expects 0, 1 or 2")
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


_TWO_FROM_J = {"1/2": 1, "3/2": 3, "5/2": 5, "7/2": 7}
_J_FROM_TWO = {value: key for key, value in _TWO_FROM_J.items()}


def validate_j(text):
    text = str(text).strip()
    if text not in _TWO_FROM_J:
        raise ValueError("J expects 1/2, 3/2, 5/2 or 7/2")
    return text


def _two_spin(text):
    return 1 if text == "1/2" else 3


def stretched_j(l, s):
    """Return the stretched coupling J=L+S as a half-integer string."""
    return _J_FROM_TWO[2 * int(l) + _two_spin(s)]


def _j_allowed(l, s, j):
    two_l = 2 * int(l)
    two_s = _two_spin(s)
    two_j = _TWO_FROM_J[j]
    return (abs(two_l - two_s) <= two_j <= two_l + two_s and
            (two_j - two_l - two_s) % 2 == 0)


def _valid_j_text(l, s):
    two_l = 2 * int(l)
    two_s = _two_spin(s)
    values = range(abs(two_l - two_s), two_l + two_s + 1, 2)
    return ", ".join(_J_FROM_TWO[value] for value in values)


def sector_values_from_fields(z, l, s, j, t):
    """Validate the A=3 sector fields and return the sector tuple."""
    two_mt = 2 * int(z) - 3
    two_l = 2 * int(l)
    two_s = _two_spin(s)
    two_j = _TWO_FROM_J[j]
    two_t = _two_spin(t)
    if not _j_allowed(l, s, j):
        raise ValueError(
            f"J={j} is not allowed for L={l}, S={s} "
            f"(valid: {_valid_j_text(l, s)})")
    if abs(two_mt) > two_t:
        raise ValueError(
            f"Z={z} (two_mt={two_mt}) requires T=3/2")
    parity = 1 if int(l) % 2 == 0 else -1
    return int(l), two_s, two_j, two_t, parity


def _candidate_fields(state, attr, value):
    values = {
        "z": state.z, "l": state.l, "s": state.s,
        "j": state.j, "t": state.t,
    }
    values[attr] = value
    if attr == "z" and abs(2 * int(value) - 3) > _two_spin(values["t"]):
        values["t"] = "3/2"
    if attr in ("l", "s") and not _j_allowed(
            values["l"], values["s"], values["j"]):
        values["j"] = stretched_j(values["l"], values["s"])
    return values


SECTOR_FIELDS = ("z", "l", "s", "j", "t")


def validate_field(state, attr, text):
    """Interactive validator: validate one field and its sector coupling."""
    validators = {
        "z": validate_z, "l": validate_l, "s": validate_s,
        "j": validate_j, "t": validate_t,
    }
    value = validators[attr](text)
    values = _candidate_fields(state, attr, value)
    sector_values_from_fields(values["z"], values["l"], values["s"],
                              values["j"], values["t"])
    return value


def field_updates(state, attr, value):
    """Companion fields auto-adjusted after a validated interactive edit."""
    values = _candidate_fields(state, attr, value)
    updates = {}
    if attr == "z" and values["t"] != state.t:
        updates["t"] = values["t"]
    if attr in ("l", "s") and values["j"] != state.j:
        updates["j"] = values["j"]
    return updates


def extra_fields(state):
    return list(EXTRA_FIELDS) + manybody.fields(state.stop_at)


def two_mt_value(z):
    return 2 * int(z) - 3


def sector_values(state):
    return sector_values_from_fields(
        state.z, state.l, state.s, state.j, state.t)


def sector_text(state):
    """Return the canonical named sector string for a validated state."""
    sector_values_from_fields(state.z, state.l, state.s, state.j, state.t)
    parity = "+" if int(state.l) % 2 == 0 else "-"
    return (f"L={state.l}, S={state.s}, J={state.j}, T={state.t}, "
            f"parity={parity}")


def _named_half(text, label):
    """Parse a physical half-integer from a named sector field."""
    try:
        two = Fraction(text.strip()) * 2
    except (ValueError, ZeroDivisionError):
        raise UIError(f"job sector {label} expects a half-integer")
    if two.denominator != 1:
        raise UIError(f"job sector {label} expects a half-integer")
    value = int(two)
    if label == "J":
        if value not in _J_FROM_TWO:
            raise UIError("job sector twoJ must be 1/2, 3/2, 5/2 or 7/2")
        return _J_FROM_TWO[value]
    if value not in (1, 3):
        raise UIError("job sector S and T must be 1/2 or 3/2")
    return "1/2" if value == 1 else "3/2"


def _named_sector_state(text):
    """Parse the named `L=..., S=..., J=..., T=..., parity=+` form."""
    fields = {}
    for raw in text.split(","):
        token = raw.strip()
        if "=" not in token:
            raise UIError(
                "job key 'sector' named form expects L=..., S=..., J=..., "
                "T=..., parity=...")
        key, value = token.split("=", 1)
        key = key.strip().lower()
        value = value.strip()
        if not key or not value:
            raise UIError(
                "job key 'sector' named form expects L=..., S=..., J=..., "
                "T=..., parity=...")
        if key not in ("l", "s", "j", "t", "parity"):
            raise UIError(f"job key 'sector' has unknown field '{key}'")
        if key in fields:
            raise UIError(f"job key 'sector' has duplicate field '{key}'")
        fields[key] = value
    if set(fields) != {"l", "s", "j", "t", "parity"}:
        raise UIError(
            "job key 'sector' named form requires L, S, J, T and parity")
    try:
        l = validate_l(fields["l"])
    except ValueError:
        raise UIError("job sector L must be 0, 1 or 2")
    s = _named_half(fields["s"], "S")
    j = _named_half(fields["j"], "J")
    t = _named_half(fields["t"], "T")
    parity_text = fields["parity"].strip()
    if parity_text in ("+", "+1", "1"):
        parity = 1
    elif parity_text in ("-", "-1"):
        parity = -1
    else:
        raise UIError("job sector parity expects + or -")
    expected = 1 if int(l) % 2 == 0 else -1
    if parity != expected:
        raise UIError("job sector parity must be (-1)^L")
    return l, s, j, t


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
    j = "1/2"
    t = "1/2"
    if "sector" in values:
        raw_sector = values["sector"]
        if "=" in raw_sector:
            l, s, j, t = _named_sector_state(raw_sector)
        else:
            parts = [part.strip() for part in raw_sector.split(",")]
            if len(parts) != 5:
                raise UIError(
                    "job key 'sector' expects L,twoS,twoJ,twoT,parity")
            try:
                il, two_s, two_j, two_t, parity = (int(p) for p in parts)
            except ValueError:
                raise UIError("job key 'sector' expects five integers")
            if il not in (0, 1, 2):
                raise UIError("job sector L must be 0, 1 or 2")
            if two_s not in (1, 3) or two_t not in (1, 3):
                raise UIError("job sector S and T must be 1/2 or 3/2")
            if two_j not in _J_FROM_TWO:
                raise UIError("job sector twoJ must be 1/2, 3/2, 5/2 or 7/2")
            expected_parity = 1 if il % 2 == 0 else -1
            if parity != expected_parity:
                raise UIError("job sector parity must be (-1)^L")
            l = str(il)
            s = "1/2" if two_s == 1 else "3/2"
            j = _J_FROM_TWO[two_j]
            t = "1/2" if two_t == 1 else "3/2"
    z = "1"
    if "two_mt" in values:
        try:
            two_mt = int(values["two_mt"])
        except ValueError:
            raise UIError("job key 'two_mt' expects an integer")
        if two_mt not in (-3, -1, 1, 3):
            raise UIError(
                "A=3 job key 'two_mt' supports -3 (Z=0), -1 (Z=1), "
                "1 (Z=2) or 3 (Z=3)")
        z = str((two_mt + 3) // 2)
    try:
        sector_values_from_fields(z, l, s, j, t)
    except ValueError as exc:
        raise UIError(f"job sector/two_mt inconsistent: {exc}")
    return {"z": z, "l": l, "s": s, "j": j, "t": t}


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
               j=None, t="1/2", a=None, re=None, R=None, singlet_a=None,
               singlet_re=None, singlet_R=None, triplet_a=None,
               triplet_re=None, triplet_R=None):
    """Build job values for `a3 new` (only given keys are overridden)."""
    z = validate_z(z)
    l = validate_l(l)
    s = validate_s(s)
    j = validate_j(j) if j is not None else stretched_j(l, s)
    t = validate_t(t)
    sector_values_from_fields(z, l, s, j, t)
    state = FormState(
        set_number=set_number, inventory="", basis="", omega0="", stop_at="",
        overlap_tolerance="", overlap_default="", run_dir="", z=z, l=l, s=s,
        j=j, t=t)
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
