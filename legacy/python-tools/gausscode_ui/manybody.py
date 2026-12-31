"""Shared H0/W1 3NF/4NF numeric fields and native query (R209).

The native force-set reader defines 3NF/4NF through `term`/`term_w1`
lists (`b,kappa,strength`) and `no_h0_*`/`no_w1_*` disable flags.  This
module maps the UI's four many-body fields (`kappa,strength` or `no`) to
that representation and queries the native `manybody` command for
inventory defaults.
"""

import os
import subprocess

from . import deps
from .deps import ROOT, UIError

TERMS = (
    ("h0_three_nf", "H0 3NF", "no_h0_3nf", "3", "h0", "h0_3nf"),
    ("h0_four_nf", "H0 4NF", "no_h0_4nf", "4", "h0", "h0_4nf"),
    ("w1_three_nf", "W1 3NF", "no_w1_3nf", "3", "w1", "w1_3nf"),
    ("w1_four_nf", "W1 4NF", "no_w1_4nf", "4", "w1", "w1_4nf"),
)
ATTRS = tuple(term[0] for term in TERMS)
_QUERY_KEYS = {term[5]: term[0] for term in TERMS}
_TERM_KEYS = {"h0": "term", "w1": "term_w1"}


def _attrs_for(placement):
    return [term for term in TERMS if term[4] == placement]


def fields(stop_at=None):
    out = [(attr, f"{label} (kappa,strength)", "manybody",
            f"{label} as kappa_fm2,strength_MeV or no to disable; "
            "default from the inventory query")
           for attr, label, _disable, _rank, _placement, _qkey in TERMS]
    if str(stop_at or "").strip().upper() == "H0":
        out = [field for field in out if not field[0].startswith("w1_")]
    return out


def parse_pair(text, what="many-body"):
    value = str(text).strip()
    if value.lower() in ("no", "none", "off"):
        return "no"
    parts = [part.strip() for part in value.split(",")]
    if len(parts) != 2:
        raise ValueError(f"{what} expects kappa_fm2,strength or no")
    try:
        kappa = float(parts[0])
        strength = float(parts[1])
    except ValueError:
        raise ValueError(f"{what} expects kappa_fm2,strength or no")
    if not (kappa > 0.0) or kappa == float("inf") or strength != strength:
        raise ValueError(f"{what} expects kappa_fm2>0 and finite strength")
    if abs(strength) == float("inf"):
        raise ValueError(f"{what} expects kappa_fm2>0 and finite strength")
    return f"{kappa!r},{strength!r}"


def validate_value(text):
    return parse_pair(text)


def parse_job_flag(value):
    return str(value).strip().lower() in ("on", "true", "yes")


def parse_term_list(text, placement):
    out = {term[0]: "no" for term in _attrs_for(placement)}
    tokens = str(text).split()
    if not tokens:
        raise UIError(f"job {_TERM_KEYS[placement]} expects at least one "
                      "b,kappa,strength term")
    for token in tokens:
        parts = token.split(",")
        if len(parts) != 3:
            raise UIError(
                f"job {_TERM_KEYS[placement]} expects b,kappa,strength")
        try:
            body = int(parts[0])
            kappa = float(parts[1])
            strength = float(parts[2])
        except ValueError:
            raise UIError(
                f"job {_TERM_KEYS[placement]} expects b,kappa,strength")
        if body not in (3, 4):
            raise UIError(
                f"job {_TERM_KEYS[placement]} body rank must be 3 or 4")
        if not (kappa > 0.0) or kappa == float("inf") or \
                strength != strength or abs(strength) == float("inf"):
            raise UIError(
                f"job {_TERM_KEYS[placement]} needs kappa>0 and finite "
                "strength")
        attr = f"{placement}_{'three' if body == 3 else 'four'}_nf"
        out[attr] = f"{kappa!r},{strength!r}"
    return out


def parse_query_output(text):
    out = {}
    for raw in text.splitlines():
        line = raw.strip()
        if not line or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        if key not in _QUERY_KEYS:
            continue
        attr = _QUERY_KEYS[key]
        value = value.strip()
        if value.lower() in ("none", "no", ""):
            out[attr] = "no"
        else:
            try:
                out[attr] = parse_pair(value, key)
            except ValueError as exc:
                raise UIError(str(exc))
    missing = [term[5] for term in TERMS if term[0] not in out]
    if missing:
        raise UIError(
            "gausscode-cgv2 manybody output missing: " + ", ".join(missing))
    return out


def query_manybody(binary_arg, inventory, basis=None, cwd=None,
                   extra_hint=""):
    binary_path = deps.resolve_binary(binary_arg, "cgv2", cwd)
    if not (binary_path.is_file() and os.access(binary_path, os.X_OK)):
        message = (
            f"missing cgv2 binary: {deps.display_path(binary_path)}\n"
            f"  build it with: {deps.BUILD_HINTS['cgv2']}")
        if extra_hint:
            message += f"\n  {extra_hint}"
        raise UIError(message)
    command = [str(binary_path), "manybody", "--inventory", str(inventory)]
    if basis:
        command += ["--basis", str(basis)]
    try:
        completed = subprocess.run(
            command, cwd=str(ROOT), capture_output=True, text=True)
    except OSError as exc:
        raise UIError(f"cannot run gausscode-cgv2 manybody: {exc}")
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout).strip()
        message = ("gausscode-cgv2 manybody failed "
                   f"(exit {completed.returncode})")
        if detail:
            message += f": {detail}"
        raise UIError(message)
    return parse_query_output(completed.stdout)


def defaults(query, values):
    """Effective many-body defaults from inventory query + job overrides."""
    out = dict(query)
    for placement, term_key in _TERM_KEYS.items():
        if term_key in values:
            out.update(parse_term_list(values[term_key], placement))
    for attr, _label, disable_key, _rank, _placement, _qkey in TERMS:
        if parse_job_flag(values.get(disable_key, "")):
            out[attr] = "no"
    return out


def apply_values(values, state):
    """Apply state's four many-body fields to job values."""
    state_values = {attr: getattr(state, attr, "") for attr in ATTRS}
    if not any(state_values.values()):
        return values
    stop_at = str(getattr(state, "stop_at", "")).strip().upper()
    placements = ["h0"] if stop_at == "H0" else ["h0", "w1"]
    for placement in placements:
        term_key = _TERM_KEYS[placement]
        values.pop(term_key, None)
        for term in _attrs_for(placement):
            values.pop(term[2], None)
        numeric = []
        for attr, _label, disable_key, rank, _placement, _qkey in \
                _attrs_for(placement):
            value = state_values[attr] or "no"
            if value == "no":
                values[disable_key] = "yes"
            else:
                numeric.append(f"{rank},{value}")
        if numeric:
            values[term_key] = " ".join(numeric)
    return values


def apply_cli_overrides(values, overrides, binary_arg=None, cwd=None):
    """Apply explicit a3-new many-body flags to generated job values."""
    if not overrides:
        return values
    query = None
    for placement in _TERM_KEYS:
        placement_overrides = {
            attr: value for attr, value in overrides.items()
            if any(term[0] == attr and term[4] == placement for term in TERMS)}
        if not placement_overrides:
            continue
        numeric_override = any(value != "no"
                               for value in placement_overrides.values())
        if numeric_override:
            if query is None:
                query = query_manybody(
                    binary_arg, values.get("inventory", ""),
                    values.get("basis"), cwd=cwd,
                    extra_hint="a numeric many-body override requires the "
                               "native manybody query")
            base = defaults(query, values)
            for term in _attrs_for(placement):
                values.pop(term[2], None)
            values.pop(_TERM_KEYS[placement], None)
            effective = {
                term[0]: placement_overrides.get(term[0], base[term[0]])
                for term in _attrs_for(placement)}
            numeric = []
            for attr, _label, disable_key, rank, _placement, _qkey in \
                    _attrs_for(placement):
                value = effective[attr]
                if value == "no":
                    values[disable_key] = "yes"
                else:
                    numeric.append(f"{rank},{value}")
            if numeric:
                values[_TERM_KEYS[placement]] = " ".join(numeric)
        else:
            for attr, value in placement_overrides.items():
                if value == "no":
                    for term in TERMS:
                        if term[0] == attr:
                            values[term[2]] = "yes"
    return values
