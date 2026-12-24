"""Manifest, dependency-header and deuteron summary rendering (R191)."""

import shlex
import sys
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parents[1]
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

import gausscode_report  # noqa: E402

from .deps import ROOT, display_path  # noqa: E402

FORCE_SET_COLUMNS = [
    "channel", "e0_mev", "e1_mev", "e2_mev", "cumulative_mev",
    "matter_radius_fm", "delta_matter_radius_fm",
    "point_proton_radius_fm", "charge_radius_fm", "delta_charge_radius_fm",
    "pair_h0", "pair_w1",
]
DENSE_COLUMNS = [
    "channel", "h0_mev", "energy_mev", "matter_radius_fm",
    "charge_radius_fm", "force", "range_fm", "strength_mev",
]


def _binary_label(backend):
    return "gausscode-cgv2 job" if backend == "cgv2" else "gausscode job"


def _display_command(command, plan, compact):
    if not compact:
        return shlex.join(command)
    pretty = []
    for arg in command:
        if plan.job_path is not None and arg == str(plan.job_path):
            pretty.append(display_path(plan.job_path))
        elif arg == str(plan.binary):
            pretty.append(display_path(plan.binary))
        else:
            pretty.append(arg)
    return shlex.join(pretty)


def render_manifest(plan, command=None, run_dir=None, template=None,
                    include_probe=True, compact=False):
    """Render the human-readable dependency manifest.

    `compact` is for screen output (describe): repo-relative paths and a
    12-character SHA-256 prefix.  Saved manifest.txt files use the full
    absolute paths and full hashes.
    """
    lines = []
    if plan.job_path:
        job_display = (display_path(plan.job_path) if compact
                       else str(plan.job_path))
    else:
        job_display = "(generated job)"
    lines.append(f"job: {job_display}")
    if template:
        lines.append(f"template: {display_path(template)}")
    lines.append(f"system: {plan.system}")
    lines.append(f"backend: {plan.backend} ({_binary_label(plan.backend)})")
    binary_status = "ok" if plan.binary_exists else "MISSING"
    binary_display = (display_path(plan.binary) if compact
                      else str(plan.binary))
    lines.append(f"binary: {binary_display} [{binary_status}]")
    if not plan.binary_exists:
        lines.append(f"  hint: {plan.build_hint}")
    if plan.deps:
        lines.append("dependencies:")
        for dep in plan.deps:
            if dep.path is None:
                target = "(no job key)"
            else:
                target = display_path(dep.path) if compact else str(dep.path)
            status = "ok" if dep.exists else "MISSING"
            line = f"  {dep.role:<17} {target}  {status}"
            if dep.sha256:
                digest = (dep.sha256[:12] + "..." if compact
                          else dep.sha256)
                line += f"  sha256={digest}"
            lines.append(line)
            if not dep.exists and dep.hint:
                lines.append(f"    hint: {dep.hint}")
    if plan.options:
        lines.append("options:")
        for key, value in plan.options:
            shown = value
            if compact and key in ("basis", "inventory", "nn_table_w1",
                                   "nn_table") and Path(value).is_absolute():
                shown = display_path(value)
            lines.append(f"  {key} = {shown}")
    if plan.output_keys:
        lines.append("job outputs (redirected to run dir): "
                     + ", ".join(plan.output_keys))
    if run_dir is not None:
        lines.append(f"output dir: {run_dir}")
    if command is not None:
        lines.append("run command: "
                     + _display_command(command, plan, compact))
    if include_probe:
        if plan.probe_command is not None:
            if plan.probe_supported is False:
                lines.append(
                    "probe: unsupported binary (job --check did not print "
                    "a capabilities block)")
            else:
                lines.append(
                    f"probe: {_display_command(plan.probe_command, plan, compact)} "
                    f"-> exit {plan.probe_returncode}")
            if plan.probe_stdout.strip():
                lines.append(plan.probe_stdout.rstrip("\n"))
            if plan.probe_stderr.strip():
                lines.append(plan.probe_stderr.rstrip("\n"))
        elif plan.probe_skipped:
            lines.append(f"probe: skipped ({plan.probe_skipped})")
    for problem in plan.problems:
        lines.append(f"problem: {problem.text(compact)}")
    lines.append("preflight: ok" if plan.ok else "preflight: failed")
    return "\n".join(lines) + "\n"


def dependency_header(plan, template=None, label="deuteron"):
    """Commented dependency block prepended to UI-generated job files."""
    lines = [
        f"# gausscode_ui generated {label} job",
        "# dependencies (refresh with `gausscode_ui.py describe JOB`):",
    ]
    if template:
        lines.append(f"# template: {display_path(template)}")
    lines.append(
        f"# binary: {display_path(plan.binary)}"
        + ("" if plan.binary_exists else f" (MISSING: {plan.build_hint})"))
    for dep in plan.deps:
        if dep.path is None:
            lines.append(f"# {dep.role}: MISSING ({dep.hint or 'no job key'})")
            continue
        line = f"# {dep.role}: {display_path(dep.path)}"
        if dep.exists:
            line += f" sha256={dep.sha256}"
        else:
            line += f" (MISSING: {dep.hint or 'not found'})"
        lines.append(line)
    lines.append("# outputs: csv/record redirected into the run directory")
    return "\n".join(lines) + "\n"


def format_run_result(result):
    """Format the console summary and saved paths for a run result."""
    if result.ok:
        lines = [
            f"saved: {display_path(result.directory)}",
            f"  job       {display_path(result.job_path)}",
            f"  manifest  {display_path(result.manifest_path)}",
            f"  csv       {display_path(result.csv_path)}",
            f"  record    {display_path(result.record_path)}",
            f"  log       {display_path(result.log_path)}",
        ]
        text = "\n".join(lines) + "\n"
        if result.summary:
            text += result.summary
        elif result.error:
            text += f"warning: {result.error}\n"
        return text
    lines = [
        f"run failed (exit {result.returncode}): "
        f"{display_path(result.directory)}",
        f"  log       {display_path(result.log_path)}",
    ]
    if result.error:
        lines.append(f"  reason    {result.error}")
    text = "\n".join(lines) + "\n"
    if result.log_tail:
        text += result.log_tail + "\n"
    return text


SUMMARY_LABELS = {
    "e0_mev": "E0_MeV",
    "e1_mev": "E1_MeV",
    "e2_mev": "E2_MeV",
    "cumulative_mev": "E_cumulative_MeV",
    "matter_radius_fm": "r_m_fm",
    "delta_matter_radius_fm": "Δr_m_fm",
    "point_proton_radius_fm": "r_p_fm",
    "charge_radius_fm": "r_ch_fm",
    "delta_charge_radius_fm": "Δr_ch_fm",
    "pair_h0": "pair_H0",
    "pair_w1": "pair_W1",
    "h0_mev": "h0_MeV",
    "energy_mev": "E_MeV",
    "range_fm": "R_fm",
    "strength_mev": "g_MeV",
}


def _summary_label(name):
    """Physics display label for a CSV column; CSV headers stay untouched."""
    return SUMMARY_LABELS.get(name, name)


def _format_pair_value(text):
    """Format a native pair record with physics symbols and units."""
    if not text:
        return text
    parts = {}
    for token in text.split(","):
        if ":" not in token:
            return text
        key, value = token.split(":", 1)
        parts[key] = value
    if set(parts) == {"common", "range"}:
        return (f"g_s = g_t = {parts['common']} MeV, "
                f"R = {parts['range']} fm")
    if set(parts) == {"singlet", "triplet", "range"}:
        return (f"g_s = {parts['singlet']} MeV, "
                f"g_t = {parts['triplet']} MeV, R = {parts['range']} fm")
    if set(parts) == {"singlet", "triplet", "range_s", "range_t"}:
        return (f"g_s = {parts['singlet']} MeV, R_s = {parts['range_s']} fm; "
                f"g_t = {parts['triplet']} MeV, R_t = {parts['range_t']} fm")
    return text


def _record_field(record_text, key):
    """Return the value of `key=...` (or `key ...`) from a native record."""
    for line in (record_text or "").splitlines():
        tokens = line.split()
        for index, token in enumerate(tokens):
            if token.startswith(key + "="):
                return token.split("=", 1)[1]
            if token == key:
                return tokens[index + 1] if index + 1 < len(tokens) else ""
    return ""


def _format_observables(text):
    """Format a native `pair_observables` token with physics symbols."""
    if not text:
        return ""
    body = text[3:] if text.startswith("h0:") else text
    if body.startswith("common:"):
        parts = {}
        for token in body[len("common:"):].split(","):
            if "=" not in token:
                return ""
            key, value = token.split("=", 1)
            parts[key] = value
        if set(parts) != {"a", "re"}:
            return ""
        return f"a = {parts['a']} fm, r_e = {parts['re']} fm"
    if body.startswith("singlet:"):
        channels = body.split(";")
        if len(channels) != 2 or not channels[1].startswith("triplet:"):
            return ""
        parts_by_channel = (
            ("1S0", channels[0][len("singlet:"):]),
            ("3S1", channels[1][len("triplet:"):]),
        )
        formatted = []
        for label, fields in parts_by_channel:
            parts = {}
            for token in fields.split(","):
                if "=" not in token:
                    return ""
                key, value = token.split("=", 1)
                parts[key] = value
            if set(parts) != {"a", "re"}:
                return ""
            formatted.append(
                f"{label} a = {parts['a']} fm, r_e = {parts['re']} fm")
        return "; ".join(formatted)
    return ""


def summary_text(csv_path, values, backend, record_text=""):
    """Render selected results as physics `label: value` lines.

    Values are copied verbatim from the CSV (no rounding or reformatting);
    one quantity per line, one block per channel separated by a blank
    line. CSV headers stay lowercase (`e0_mev`) and the native pair
    records are only formatted for display (`g_s`, `g_t`, `R` with units).
    When the native record carries `pair_observables=...`, a derived
    `H0 a/r_e:` line is appended to each channel block.
    """
    observables = _format_observables(_record_field(
        record_text, "pair_observables"))
    header, rows = gausscode_report.read_csv(str(csv_path))
    if "e0_mev" in header:
        columns = FORCE_SET_COLUMNS
    else:
        columns = DENSE_COLUMNS
    columns = [name for name in columns if name in header]
    index = {name: header.index(name) for name in columns}
    blocks = []
    for row in rows:
        lines = []
        for name in columns:
            value = row[index[name]]
            if name in ("pair_h0", "pair_w1"):
                value = _format_pair_value(value)
            lines.append(f"{_summary_label(name)}: {value}")
        if observables:
            lines.append(f"H0 a/r_e: {observables}")
        blocks.append("\n".join(lines))
    body = "\n\n".join(blocks) + "\n"
    if backend == "cgv2":
        stop = values.get("stop_at", "W2")
        return f"stop level: {stop}\n\n{body}"
    return body
