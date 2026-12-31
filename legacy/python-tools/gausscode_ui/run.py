"""Thin run glue for gausscode_ui (R191).

One job, one run directory: the native `job` command does all physics and
output formatting; this module only creates the directory, snapshots the
job and manifest, captures the log, passes absolute output paths, and
decorates the result with the selected summary table.
"""

import os
import subprocess
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Optional

from . import render
from .deps import ROOT, UIError, inspect_job


@dataclass
class RunResult:
    ok: bool
    directory: Path
    job_path: Path
    manifest_path: Path
    log_path: Path
    csv_path: Path
    record_path: Path
    command: list
    returncode: int
    error: str = ""
    summary: str = ""
    log_tail: str = ""
    problems: list = field(default_factory=list)


def default_run_dir(job_path, now=None):
    """Default run directory: ROOT/runs/<parent>-<stem>-<YYYYMMDD-HHMMSS>/."""
    job_path = Path(job_path)
    parent = job_path.resolve().parent.name or "job"
    stamp = (now or datetime.now()).strftime("%Y%m%d-%H%M%S")
    return ROOT / "runs" / f"{parent}-{job_path.stem}-{stamp}"


def prepare_run_dir(out_dir, cwd=None, force=False):
    """Resolve an exact run directory and create it (refuse existing)."""
    path = Path(out_dir)
    if not path.is_absolute():
        path = (Path.cwd() if cwd is None else Path(cwd)) / path
    path = path.resolve()
    if path.exists():
        if not force:
            raise UIError(
                f"run directory already exists: {path} "
                "(use --force to overwrite)")
        if not path.is_dir():
            raise UIError(f"run path is not a directory: {path}")
    path.mkdir(parents=True, exist_ok=True)
    return path


def make_command(binary, input_job, run_dir):
    """Native job command with absolute output paths in the run directory."""
    return [
        str(binary), "job", str(input_job),
        f"csv={Path(run_dir) / 'out.csv'}",
        f"record={Path(run_dir) / 'out.rec'}",
        "format=table",
    ]


def _log_tail(path, lines=20):
    try:
        text = Path(path).read_text(errors="replace")
    except OSError:
        return ""
    tail = text.splitlines()[-lines:]
    return "\n".join(tail)


def execute(plan, run_dir, input_job):
    """Run the native job command in a prepared run directory."""
    run_dir = Path(run_dir)
    csv_path = run_dir / "out.csv"
    record_path = run_dir / "out.rec"
    log_path = run_dir / "run.log"
    manifest_path = run_dir / "manifest.txt"
    command = make_command(plan.binary, input_job, run_dir)
    manifest_path.write_text(
        render.render_manifest(plan, command=command, run_dir=run_dir,
                               include_probe=False))
    env = dict(os.environ)
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    with open(log_path, "w") as stream:
        completed = subprocess.run(
            command, cwd=str(ROOT), env=env, stdout=stream,
            stderr=subprocess.STDOUT)
    ok = completed.returncode == 0 and csv_path.is_file()
    with open(manifest_path, "a") as stream:
        stream.write(f"run: exit {completed.returncode}\n")
        stream.write(f"result: {'ok' if ok else 'failed'}\n")
        stream.write(f"csv: {'written' if csv_path.is_file() else 'missing'}\n")
    result = RunResult(
        ok=ok,
        directory=run_dir,
        job_path=Path(input_job),
        manifest_path=manifest_path,
        log_path=log_path,
        csv_path=csv_path,
        record_path=record_path,
        command=command,
        returncode=completed.returncode,
    )
    if ok:
        try:
            record_text = (record_path.read_text()
                           if record_path.is_file() else "")
            result.summary = render.summary_text(
                csv_path, plan.values, plan.backend, record_text=record_text)
        except (OSError, ValueError) as exc:
            result.error = f"summary failed: {exc}"
    else:
        if completed.returncode != 0:
            result.error = f"native job failed (exit {completed.returncode})"
        else:
            result.error = "native job did not write out.csv"
        result.log_tail = _log_tail(log_path)
    return result


def _preflight_error(plan):
    lines = ["job preflight failed:"]
    for problem in plan.problems:
        lines.append(f"  {problem.text(compact=True)}")
    if not plan.binary_exists:
        lines.append(f"  hint: {plan.build_hint}")
    for dep in plan.deps:
        if not dep.exists and dep.hint:
            lines.append(f"  hint: {dep.hint}")
    return UIError("\n".join(lines))


def run_job(job_arg, out_dir=None, force=False, binary=None, cwd=None):
    """Run an existing job file through the native `job` command."""
    plan = inspect_job(job_arg, binary=binary, probe=False, cwd=cwd)
    if not plan.ok:
        raise _preflight_error(plan)
    if out_dir is None:
        run_dir = prepare_run_dir(
            default_run_dir(plan.job_path), cwd=cwd, force=force)
    else:
        run_dir = prepare_run_dir(out_dir, cwd=cwd, force=force)
    snapshot = run_dir / "job.txt"
    snapshot.write_text(plan.job_path.read_text())
    return execute(plan, run_dir, plan.job_path)


def execute_generated(plan, job_text, run_dir):
    """Write a generated job into a prepared run directory and execute it."""
    run_dir = Path(run_dir)
    job_file = run_dir / "job.txt"
    job_file.write_text(job_text)
    plan.job_path = job_file
    plan.job_arg = str(job_file)
    return execute(plan, run_dir, job_file)
