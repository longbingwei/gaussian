"""Manifest, dependency-header and deuteron summary rendering (R191)."""

import shlex
import sys
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parents[1]
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

import gausscode_report  # noqa: E402

from .deps import ROOT  # noqa: E402

FORCE_SET_COLUMNS = [
    "channel", "e0_mev", "e1_mev", "e2_mev", "cumulative_mev",
    "matter_radius_fm", "charge_radius_fm", "pair_h0", "pair_w1",
]
DENSE_COLUMNS = [
    "channel", "h0_mev", "energy_mev", "matter_radius_fm",
    "charge_radius_fm", "force", "range_fm", "strength_mev",
]


def display_path(path):
    """Repo-root-relative display path for generated comments."""
    try:
        return str(Path(path).resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def _binary_label(backend):
    return "gausscode-cgv2 job" if backend == "cgv2" else "gausscode job"


def render_manifest(plan, command=None, run_dir=None, template=None,
                    include_probe=True):
    """Render the human-readable dependency manifest."""
    lines = []
    job_display = str(plan.job_path) if plan.job_path else "(generated job)"
    lines.append(f"job: {job_display}")
    if template:
        lines.append(f"template: {template}")
    lines.append(f"system: {plan.system}")
    lines.append(f"backend: {plan.backend} ({_binary_label(plan.backend)})")
    binary_status = "ok" if plan.binary_exists else "MISSING"
    lines.append(f"binary: {plan.binary} [{binary_status}]")
    if not plan.binary_exists:
        lines.append(f"  hint: {plan.build_hint}")
    if plan.deps:
        lines.append("dependencies:")
        for dep in plan.deps:
            target = str(dep.path) if dep.path else "(no job key)"
            status = "ok" if dep.exists else "MISSING"
            line = f"  {dep.role:<17} {target}  {status}"
            if dep.sha256:
                line += f"  sha256={dep.sha256}"
            lines.append(line)
            if not dep.exists and dep.hint:
                lines.append(f"    hint: {dep.hint}")
    if plan.options:
        joined = " ".join(f"{key}={value}" for key, value in plan.options)
        lines.append(f"options: {joined}")
    if plan.output_keys:
        lines.append("job outputs (redirected to run dir): "
                     + ", ".join(plan.output_keys))
    if run_dir is not None:
        lines.append(f"output dir: {run_dir}")
    if command is not None:
        lines.append("run command: " + shlex.join(command))
    if include_probe:
        if plan.probe_command is not None:
            lines.append(
                f"probe: {shlex.join(plan.probe_command)} "
                f"-> exit {plan.probe_returncode}")
            if plan.probe_stdout.strip():
                lines.append(plan.probe_stdout.rstrip("\n"))
            if plan.probe_stderr.strip():
                lines.append(plan.probe_stderr.rstrip("\n"))
        elif plan.probe_skipped:
            lines.append(f"probe: skipped ({plan.probe_skipped})")
    for problem in plan.problems:
        lines.append(f"problem: {problem}")
    lines.append("status: ok" if plan.ok else "status: preflight failed")
    return "\n".join(lines) + "\n"


def dependency_header(plan, template=None):
    """Commented dependency block prepended to UI-generated job files."""
    lines = [
        "# gausscode_ui generated deuteron job",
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
            f"saved: {result.directory}",
            f"  job       {result.job_path}",
            f"  manifest  {result.manifest_path}",
            f"  csv       {result.csv_path}",
            f"  record    {result.record_path}",
            f"  log       {result.log_path}",
        ]
        text = "\n".join(lines) + "\n"
        if result.summary:
            text += result.summary
        elif result.error:
            text += f"warning: {result.error}\n"
        return text
    lines = [
        f"run failed (exit {result.returncode}): {result.directory}",
        f"  log       {result.log_path}",
    ]
    if result.error:
        lines.append(f"  reason    {result.error}")
    text = "\n".join(lines) + "\n"
    if result.log_tail:
        text += result.log_tail + "\n"
    return text


def summary_text(csv_path, values, backend):
    """Render the selected deuteron columns from a canonical CSV file."""
    header, rows = gausscode_report.read_csv(str(csv_path))
    if "e0_mev" in header:
        columns = FORCE_SET_COLUMNS
    else:
        columns = DENSE_COLUMNS
    columns = [name for name in columns if name in header]
    selected_header, selected_rows = gausscode_report.select_columns(
        header, rows, columns)
    text = gausscode_report.render_text(selected_header, selected_rows)
    if backend == "cgv2":
        stop = values.get("stop_at", "W2")
        return f"stop_at: {stop}\n{text}\n"
    return text + "\n"
