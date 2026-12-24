"""Interactive deuteron form for gausscode_ui (R191).

A line-based wizard over the deuteron template: each field shows its
default, Enter keeps it, `?` shows help, `q` quits.  The review step runs
`gausscode-cgv2 job FILE --check` through the normal dependency plan; a
failed probe returns to the change-field menu.  The generated job is
written to <run dir>/job.txt (with a dependency comment header) and is
the job passed to the native `job` command.
"""

import dataclasses
import os
import sys
import tempfile
from pathlib import Path

from . import a3, deps, deuteron, manybody, render, run
from .deps import ROOT, UIError, display_path
from .job import read_job


class _Quit(Exception):
    pass


class _Eof(Exception):
    pass


SYSTEM_FIELD = (
    "system", "system", "system",
    "System to study: deuteron (A=2) or a3 (A=3 triton/3He/3n/3p; "
    "triton alias)")

_SYSTEM_ALIASES = {
    "deuteron": "deuteron", "a2": "deuteron", "d": "deuteron",
    "a3": "a3", "triton": "a3", "3h": "a3", "3he": "a3",
}

FIELDS_PRE = [
    ("set_number", "force set", "set",
     "Force set 0|1|2; rewrites inventory to the set template's default "
     "inventory"),
    ("inventory", "inventory", "text",
     "Force-set inventory path (relative to repo root); advanced override"),
    ("basis", "basis", "text",
     "Basis fixture path (relative to repo root)"),
    ("omega0", "trap (ħω0, MeV)", "trap",
     "Trap strength h0 = ħω0 in MeV (job key omega0)"),
    ("stop_at", "stop level", "stop",
     "Perturbation stop level H0|W1|W2 (default H0)"),
    ("overlap_tolerance", "overlap tolerance", "tolerance",
     "Positive overlap tolerance; empty uses the fixture default shown "
     "in brackets"),
]

RUN_DIR_FIELD = (
    "run_dir", "run directory", "path",
    "Output directory (job.txt, manifest.txt, run.log, out.csv, out.rec)")

TARGET_FIELDS_COMMON = [
    ("h0_a", "H0 a (fm)", "target",
     "Common H0 pair scattering length a in fm; enter none to unset "
     "(needs two of a, r_e, R)"),
    ("h0_re", "H0 r_e (fm)", "target",
     "Common H0 pair effective range r_e in fm; enter none to unset"),
    ("h0_range", "H0 R (fm)", "target",
     "Fixed common H0 pair range R in fm; enter none to unset "
     "(omit to solve R from a and r_e)"),
]

TARGET_FIELDS_CHANNEL = [
    ("h0_singlet_a", "H0 1S0 a (fm)", "target",
     "1S0 H0 pair scattering length a in fm; enter none to unset "
     "(needs two of a, r_e, R)"),
    ("h0_singlet_re", "H0 1S0 r_e (fm)", "target",
     "1S0 H0 pair effective range r_e in fm; enter none to unset"),
    ("h0_singlet_R", "H0 1S0 R (fm)", "target",
     "Fixed 1S0 H0 pair range R in fm; enter none to unset "
     "(omit to solve from a and r_e)"),
    ("h0_triplet_a", "H0 3S1 a (fm)", "target",
     "3S1 H0 pair scattering length a in fm; enter none to unset "
     "(needs two of a, r_e, R)"),
    ("h0_triplet_re", "H0 3S1 r_e (fm)", "target",
     "3S1 H0 pair effective range r_e in fm; enter none to unset"),
    ("h0_triplet_R", "H0 3S1 R (fm)", "target",
     "Fixed 3S1 H0 pair range R in fm; enter none to unset "
     "(omit to solve from a and r_e)"),
]


RANGE_PAIRS = {
    "h0_range": ("h0_a", "h0_re"),
    "h0_singlet_R": ("h0_singlet_a", "h0_singlet_re"),
    "h0_triplet_R": ("h0_triplet_a", "h0_triplet_re"),
}


def _all_target_fields(state):
    return (TARGET_FIELDS_CHANNEL if state.set_number == "2"
            else TARGET_FIELDS_COMMON)


def _range_active(state, a_attr, re_attr, range_attr):
    """True when fixed R is set or exactly one of (a, r_e) is set."""
    if getattr(state, range_attr):
        return True
    return bool(getattr(state, a_attr)) != bool(getattr(state, re_attr))


def _target_fields(state):
    fields = []
    for field in _all_target_fields(state):
        attr = field[0]
        if attr in RANGE_PAIRS:
            a_attr, re_attr = RANGE_PAIRS[attr]
            if not _range_active(state, a_attr, re_attr, attr):
                continue
        fields.append(field)
    return fields


def _extra_fields(state, form):
    getter = getattr(form, "extra_fields", None)
    return list(getter(state)) if getter is not None else []


def _form_key(form):
    return getattr(form, "KEY", "deuteron")


def _form_for_key(key):
    return a3 if key == "a3" else deuteron


def validate_system(text):
    value = text.strip().lower()
    if value not in _SYSTEM_ALIASES:
        raise ValueError("system expects deuteron or a3")
    return _SYSTEM_ALIASES[value]


def _fields(state, form, include_system=False):
    prefix = [SYSTEM_FIELD] if include_system else []
    return (prefix + list(FIELDS_PRE) + _extra_fields(state, form) +
            list(_target_fields(state)) + [RUN_DIR_FIELD])


def _display(value):
    return value if value != "" else "(fixture default)"


def _field_display(attr, value, form, state=None):
    if attr == "system":
        return _form_key(form)
    if attr in form.TARGET_JOB_KEYS:
        return value if value != "" else "(unset)"
    if attr == "overlap_tolerance" and value == "":
        default = (getattr(state, "overlap_default", "")
                   if state is not None else "")
        return default or deps.NATIVE_OVERLAP_TOLERANCE
    if attr == "run_dir" and value:
        return display_path(value)
    return _display(value)


def _ask(label, current, display_text, help_text, validate, input_func):
    while True:
        try:
            raw = input_func(f"{label} [{display_text}]: ")
        except EOFError:
            raise _Eof()
        text = raw.strip()
        if text == "?":
            print(f"  {help_text}")
            continue
        if text in ("q", "Q"):
            raise _Quit()
        if text == "":
            text = current
        try:
            return validate(text)
        except ValueError as exc:
            print(f"  {exc}")


def _prefill_targets(state, defaults, form):
    """Fill the current set's target fields with native defaults.

    Explicit target values (for example from `interactive --job BASE`) are
    kept as a set and never mixed with default-filled companion fields.
    """
    attrs = form.target_attrs_for_set(state.set_number)
    if any(getattr(state, attr) for attr in attrs):
        return state
    updates = {attr: value for attr, value in defaults.items()
               if attr in attrs and value}
    return dataclasses.replace(state, **updates) if updates else state


def _prompt_system(state, form, input_func, prefill_state):
    current = _form_key(form)
    value = _ask("system", current, current, SYSTEM_FIELD[3],
                 validate_system, input_func)
    if value == current:
        return state, form
    new_form = _form_for_key(value)
    new_state = new_form.initial_state(state.set_number)
    if prefill_state is not None:
        new_state = prefill_state(new_state, new_form)
    return new_state, new_form


def _prompt_field(state, attr, label, kind, help_text, input_func,
                  prefill_state, form):
    current = getattr(state, attr)
    display = _field_display(attr, current, form, state)
    if kind == "set":
        value = _ask(label, current, display, help_text,
                     form.validate_set, input_func)
        if value == state.set_number:
            return state
        # Switching the set rewrites the default inventory, resets the base
        # to the new template (dropping base-only keys such as nn_table_w1)
        # and clears H0 targets because their common/per-channel form changes.
        cleared = {attr: "" for attr in form.TARGET_JOB_KEYS}
        new_state = dataclasses.replace(
            state, set_number=value,
            inventory=form.default_inventory(value),
            base_values=form.base_values(value),
            **cleared)
        if prefill_state is not None:
            new_state = prefill_state(new_state, form)
        return new_state
    if kind == "text":
        validate = lambda text: form.validate_nonempty(label, text)
    elif kind == "trap":
        validate = form.validate_trap
    elif kind == "stop":
        validate = form.validate_stop_at
    elif kind == "tolerance":
        validate = form.validate_tolerance
    elif kind == "target":
        validate = form.validate_target
    elif hasattr(form, f"validate_{kind}"):
        validate = getattr(form, f"validate_{kind}")
    else:  # path
        validate = lambda text: form.validate_nonempty("run dir", text)
    if (hasattr(form, "validate_field") and
            attr in getattr(form, "SECTOR_FIELDS", ())):
        validate = lambda text: form.validate_field(state, attr, text)
    value = _ask(label, current, display, help_text, validate, input_func)
    updates = {attr: value}
    if hasattr(form, "field_updates"):
        updates.update(form.field_updates(state, attr, value))
    if attr == "basis":
        updates["overlap_default"] = deps.fixture_overlap_tolerance(value)
    return dataclasses.replace(state, **updates)


def _full_form(state, input_func, prefill_state, form,
               include_system=False):
    if include_system:
        state, form = _prompt_system(
            state, form, input_func, prefill_state)
    print(f"gausscode UI - {getattr(form, 'TITLE', 'deuteron')} "
          "(Enter keeps the default; ? shows help; q quits)")
    for attr, label, kind, help_text in FIELDS_PRE:
        state = _prompt_field(state, attr, label, kind, help_text, input_func,
                              prefill_state, form)
    for attr, label, kind, help_text in _extra_fields(state, form):
        state = _prompt_field(state, attr, label, kind, help_text, input_func,
                              prefill_state, form)
    for attr, label, kind, help_text in _all_target_fields(state):
        if attr in RANGE_PAIRS:
            a_attr, re_attr = RANGE_PAIRS[attr]
            if not _range_active(state, a_attr, re_attr, attr):
                continue
        state = _prompt_field(state, attr, label, kind, help_text, input_func,
                              prefill_state, form)
    state = _prompt_field(state, *RUN_DIR_FIELD, input_func,
                          prefill_state, form)
    return state, form


def _change_menu(state, input_func, prefill_state, form,
                 include_system=False):
    print("Change which field?")
    fields = _fields(state, form, include_system)
    aliases = {
        "system": "system",
        "set": "set_number",
        "trap": "omega0",
        "stop-at": "stop_at",
        "overlap-tolerance": "overlap_tolerance",
        "run dir": "run_dir",
    }
    for index, (attr, label, kind, help_text) in enumerate(fields, 1):
        value = (_form_key(form) if attr == "system"
                 else getattr(state, attr))
        print(f"  {index}) {label} = "
              f"{_field_display(attr, value, form, state)}")
        aliases[str(index)] = attr
        aliases[attr] = attr
        aliases[label.split(" (", 1)[0]] = attr
        aliases[label] = attr
    print("  q) quit")
    while True:
        try:
            raw = input_func("> ")
        except EOFError:
            raise _Eof()
        text = raw.strip()
        if text in ("q", "Q"):
            raise _Quit()
        if text == "?":
            print("  enter a field number or name, or q to quit")
            continue
        attr = aliases.get(text)
        if attr is None:
            print("  choose a field number or name, or q")
            continue
        if attr == "system" and include_system:
            return _prompt_system(state, form, input_func, prefill_state)
        for field_attr, label, kind, help_text in fields:
            if field_attr == attr:
                state = _prompt_field(
                    state, attr, label, kind, help_text, input_func,
                    prefill_state, form)
                return state, form


def _generated_plan(values, state, binary, form):
    template = form.template_path(state.set_number)
    base_plan = deps.build_plan(values, None, "generated job", binary=binary,
                                probe=False)
    full_text = (render.dependency_header(
        base_plan, template=template,
        label=getattr(form, "HEADER_LABEL", "deuteron"))
        + form.job_body(values))
    with tempfile.TemporaryDirectory() as tmp:
        temp_job = Path(tmp) / "job.txt"
        temp_job.write_text(full_text)
        plan = deps.inspect_job(str(temp_job), binary=binary, probe=True,
                                cwd=ROOT)
    return plan, full_text


def _review_text(plan, state, form, include_system=False):
    lines = ["Review"]
    for attr, label, kind, help_text in _fields(state, form, include_system):
        value = (_form_key(form) if attr == "system"
                 else getattr(state, attr))
        lines.append(f"  {label:<19} "
                     f"{_field_display(attr, value, form, state)}")
    lines.append(f"  binary              {display_path(plan.binary)} "
                 + ("[ok]" if plan.binary_exists else "[MISSING]"))
    if plan.probe_command is not None:
        if plan.probe_supported is False:
            lines.append(
                "  probe               unsupported binary (job --check did "
                "not print a capabilities block)")
        else:
            lines.append(f"  probe               exit {plan.probe_returncode}")
    elif plan.probe_skipped:
        lines.append(f"  probe               skipped ({plan.probe_skipped})")
    for problem in plan.problems:
        lines.append(f"  problem             {problem.text(compact=True)}")
    text = "\n".join(lines)
    if plan.probe_stdout.strip():
        text += "\n" + plan.probe_stdout.rstrip("\n")
    if plan.probe_stderr.strip():
        text += "\n" + plan.probe_stderr.rstrip("\n")
    return text


def _fresh_run_dir(state, form):
    """New timestamped default run dir, avoiding the previous/existing path."""
    base = Path(form.default_run_dir(state.set_number))
    candidate = base
    counter = 2
    previous = Path(state.run_dir) if state.run_dir else None
    while candidate.exists() or (previous is not None and
                                 candidate == previous):
        candidate = base.with_name(f"{base.name}-{counter}")
        counter += 1
    return str(candidate)


def _run_generated(state, full_text, binary, force, cwd, form):
    out_dir = Path(state.run_dir)
    values = form.build_values(state)
    run_dir = run.prepare_run_dir(out_dir, cwd=cwd, force=force)
    plan = deps.build_plan(values, run_dir / "job.txt",
                           str(run_dir / "job.txt"), binary=binary, cwd=cwd,
                           probe=False)
    if not plan.ok:
        raise UIError("job preflight failed: " + "; ".join(
            problem.text(compact=True) for problem in plan.problems))
    return run.execute_generated(plan, full_text, run_dir)


def run_interactive(base_job=None, binary=None, force=False, cwd=None,
                    input_func=input, form=None, prompt_system=False):
    """Run one interactive form session (deuteron or A=3); exit 0/2."""
    include_system = prompt_system
    if form is None:
        form = deuteron
    binary_path = deps.resolve_binary(binary, "cgv2", cwd)
    if not (binary_path.is_file() and os.access(binary_path, os.X_OK)):
        raise UIError(
            f"missing cgv2 binary: {display_path(binary_path)}\n"
            f"  build it with: {deps.BUILD_HINTS['cgv2']}")
    if base_job:
        resolved = deps.resolve_job_path(base_job, cwd)
        if include_system:
            try:
                base_values = read_job(resolved)
            except OSError as exc:
                raise UIError(f"cannot read job file {resolved}: {exc}")
            system = base_values.get("system", "")
            if system in ("triton",):
                form = a3
            elif system in ("deuteron",):
                form = deuteron
        try:
            state = form.state_from_job(resolved)
        except ValueError as exc:
            raise UIError(str(exc))
    else:
        state = form.initial_state("0")

    def prefill_state(state, form):
        targets = form.native_default_targets(
            binary_path, state.set_number, cwd=cwd,
            extra_hint="interactive requires the native defaults query")
        state = _prefill_targets(state, targets, form)
        if getattr(form, "MANY_BODY", False):
            query = manybody.query_manybody(
                binary_path, state.inventory, state.basis, cwd=cwd,
                extra_hint="interactive requires the native manybody query")
            state = dataclasses.replace(
                state, **manybody.defaults(query, state.base_values))
        return state

    state = prefill_state(state, form)
    if sys.stdin.isatty():
        try:
            import readline  # noqa: F401
        except ImportError:
            pass
    try:
        state, form = _full_form(
            state, input_func, prefill_state, form, include_system)
        while True:
            values = form.build_values(state)
            plan, full_text = _generated_plan(values, state, binary, form)
            print(_review_text(plan, state, form, include_system))
            if not plan.ok:
                print("preflight failed; change a field or quit.")
                state, form = _change_menu(
                    state, input_func, prefill_state, form, include_system)
                continue
            action = None
            while True:
                try:
                    answer = input_func(
                        "Run? [Y/n, c=change, q=quit]: ").strip().lower()
                except EOFError:
                    print()
                    return 0
                if answer in ("", "y", "yes"):
                    action = "run"
                    break
                if answer in ("n", "no", "q", "quit"):
                    return 0
                if answer in ("c", "change"):
                    action = "change"
                    break
                if answer == "?":
                    print("  Enter/y runs; n exits; c changes one field; "
                          "q quits.")
                    continue
                print("  enter y, n, c or q")
            if action == "change":
                state, form = _change_menu(
                    state, input_func, prefill_state, form, include_system)
                continue
            try:
                result = _run_generated(
                    state, full_text, binary, force, cwd, form)
            except UIError as exc:
                print(f"gausscode_ui: {exc}", file=sys.stderr)
                state, form = _change_menu(
                    state, input_func, prefill_state, form, include_system)
                continue
            print(render.format_run_result(result), end="")
            if not result.ok:
                return 2
            try:
                again = input_func(
                    "Again with changed parameters? [y/N]: ").strip().lower()
            except EOFError:
                print()
                return 0
            if again in ("y", "yes"):
                state = dataclasses.replace(
                    state, run_dir=_fresh_run_dir(state, form))
                state, form = _change_menu(
                    state, input_func, prefill_state, form, include_system)
                continue
            return 0
    except _Quit:
        print("bye")
        return 0
    except _Eof:
        print()
        return 0
    except KeyboardInterrupt:
        print()
        return 2
