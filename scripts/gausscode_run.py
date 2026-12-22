#!/usr/bin/env python3
"""Thin job runner for gausscode (O47, R173).

Maps system presets (or explicit job files) to `gausscode job`
invocations, performs binary/basis preflight, writes each run into an
explicit output directory (canonical CSV, optional record, command/job
snapshot and log) plus a batch summary.json, and supports --dry-run,
--threads/--workers and --fail-fast. Job files remain the source of
truth: no physics defaults are parsed or stored here and the frozen
legacy Python package is never imported.
"""

import argparse
import concurrent.futures
import json
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

PRESETS = {
    "a2": "examples/jobs/deuteron.job",
    "deuteron": "examples/jobs/deuteron.job",
    "a3": "examples/jobs/triton.job",
    "triton": "examples/jobs/triton.job",
    "a4": "examples/jobs/alpha.job",
    "alpha": "examples/jobs/alpha.job",
    "a5": "examples/jobs/nalpha.job",
    "nalpha": "examples/jobs/nalpha.job",
    "a6": "examples/jobs/a6.job",
}


def parse_job_values(path):
    """Minimal job-file reader for preflight (system/basis keys only)."""
    values = {}
    pending = ""
    for raw in Path(path).read_text().splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if line.endswith("&"):
            pending += line[:-1].strip() + " "
            continue
        line = (pending + line).strip()
        pending = ""
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        key, value = key.strip(), value.strip()
        if key and value:
            values[key] = value
    if pending:
        raise ValueError(f"{path}: trailing continuation line")
    return values


def apply_overrides(base, overrides):
    """Return a copy of base updated by key=value overrides (last wins)."""
    values = dict(base)
    for token in overrides:
        if "=" not in token:
            raise ValueError(f"override expects key=value: {token}")
        key, value = token.split("=", 1)
        key, value = key.strip(), value.strip()
        if not key or not value:
            raise ValueError(f"override expects key=value: {token}")
        values[key] = value
    return values


def resolve_target(name):
    """Map a preset alias or .job path to (slug, job path)."""
    if name in PRESETS:
        return name, ROOT / PRESETS[name]
    path = Path(name)
    if not path.is_absolute():
        candidate = Path.cwd() / path
        path = candidate if candidate.exists() else ROOT / path
    return path.stem, path


def resolve_basis(job_path):
    values = parse_job_values(job_path)
    basis = values.get("basis")
    if not basis:
        return None
    path = Path(basis)
    if not path.is_absolute():
        path = ROOT / path
    return path


def preflight_binary(binary):
    if not binary.is_file() or not os.access(binary, os.X_OK):
        return (f"missing gausscode binary: {binary}; build it with: "
                "cmake --build build --parallel")
    return None


def preflight_basis(base_values):
    basis = base_values.get("basis")
    if not basis:
        return None
    path = Path(basis)
    if not path.is_absolute():
        path = ROOT / path
    if path.is_file():
        return None
    return (f"missing basis fixture: {basis}; run from the repository root: "
            "ctest --test-dir build -R ExportFixtures")


def unique_slug(slug, used):
    candidate = re.sub(r"[^A-Za-z0-9_.-]+", "_", slug) or "job"
    if candidate not in used:
        used.add(candidate)
        return candidate
    index = 2
    while f"{candidate}_{index}" in used:
        index += 1
    name = f"{candidate}_{index}"
    used.add(name)
    return name


def build_plan(target, job_path, out_dir, binary, overrides, record,
               threads, workers):
    base = parse_job_values(job_path)
    merged = apply_overrides(base, overrides)
    directory = out_dir / target
    csv_path = directory / "output.csv"
    command = [str(binary), "job", str(job_path), *overrides,
               f"csv={csv_path}", "format=table"]
    record_path = None
    if record:
        record_path = directory / "record.txt"
        command.append(f"record={record_path}")
    env = {}
    env["OPENBLAS_NUM_THREADS"] = os.environ.get(
        "OPENBLAS_NUM_THREADS", "1")
    if threads is not None:
        env["OMP_NUM_THREADS"] = str(threads)
    elif workers > 1:
        env["OMP_NUM_THREADS"] = os.environ.get("OMP_NUM_THREADS", "1")
    return {
        "target": target,
        "job": str(job_path),
        "job_values": merged,
        "directory": directory,
        "csv": csv_path,
        "record": record_path,
        "log": directory / "run.log",
        "command": command,
        "env": env,
    }


def execute_plan(plan, dry_run, fail_fast):
    directory = plan["directory"]
    error = preflight_basis(plan["job_values"])
    if error:
        print(f"gausscode_run: {plan['target']}: {error}", file=sys.stderr)
        return {"target": plan["target"], "job": plan["job"],
                "status": "preflight-failed", "returncode": None,
                "csv": None, "record": None, "log": None,
                "command": plan["command"], "directory": str(directory),
                "error": error}
    if dry_run:
        print(f"dry-run: {plan['target']}")
        print(f"  cwd: {ROOT}")
        for key, value in plan["env"].items():
            print(f"  env: {key}={value}")
        print(f"  command: {shlex.join(plan['command'])}")
        print(f"  csv: {plan['csv']}")
        if plan["record"]:
            print(f"  record: {plan['record']}")
        return {"target": plan["target"], "job": plan["job"],
                "status": "dry-run", "returncode": None,
                "csv": str(plan["csv"]), "record": None, "log": None,
                "command": plan["command"], "directory": str(directory)}
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "job.txt").write_text(Path(plan["job"]).read_text())
    env = dict(os.environ)
    env.update(plan["env"])
    env_lines = "".join(f"  {key}={value}\n"
                        for key, value in sorted(plan["env"].items()))
    (directory / "command.txt").write_text(
        f"job: {plan['job']}\ncwd: {ROOT}\nenv:\n{env_lines}"
        f"command:\n  {shlex.join(plan['command'])}\n")
    with open(plan["log"], "w") as log:
        result = subprocess.run(plan["command"], cwd=ROOT, env=env,
                                stdout=log, stderr=subprocess.STDOUT)
    status = "ok" if result.returncode == 0 else "failed"
    if result.returncode == 0 and not Path(plan["csv"]).is_file():
        status = "failed"
    entry = {"target": plan["target"], "job": plan["job"],
             "status": status, "returncode": result.returncode,
             "csv": str(plan["csv"]) if status == "ok" else None,
             "record": str(plan["record"])
             if plan["record"] and Path(plan["record"]).is_file() else None,
             "log": str(plan["log"]),
             "command": plan["command"], "directory": str(directory)}
    if status != "ok":
        print(f"gausscode_run: {plan['target']}: failed "
              f"(exit {result.returncode}, log {plan['log']})",
              file=sys.stderr)
    return entry


def build_parser():
    parser = argparse.ArgumentParser(
        description="Run gausscode job files with preflight and outputs.")
    parser.add_argument("targets", nargs="*", help="presets (a2..a6, names) "
                        "or .job paths")
    parser.add_argument("--job", action="append", default=[],
                        help="job file overriding preset targets (repeatable)")
    parser.add_argument("--out", help="output directory (required unless "
                        "--dry-run)")
    parser.add_argument("--binary", default=str(ROOT / "build" / "gausscode"),
                        help="gausscode binary path")
    parser.add_argument("--record", action="store_true",
                        help="write record.txt per run")
    parser.add_argument("--threads", type=int,
                        help="set OMP_NUM_THREADS for child runs")
    parser.add_argument("--workers", type=int, default=1,
                        help="parallel independent jobs (default 1)")
    parser.add_argument("--dry-run", action="store_true",
                        help="print commands without creating files")
    parser.add_argument("--fail-fast", action="store_true",
                        help="stop after the first failed job (sequential)")
    return parser


def split_overrides(argv):
    flags, overrides = [], []
    for token in argv:
        if not token.startswith("-") and "=" in token:
            overrides.append(token)
        else:
            flags.append(token)
    return flags, overrides


def main(argv=None):
    tokens = sys.argv[1:] if argv is None else list(argv)
    options, overrides = split_overrides(tokens)
    args = build_parser().parse_args(options)
    try:
        if args.threads is not None and args.threads < 1:
            raise ValueError("--threads must be positive")
        if args.workers < 1:
            raise ValueError("--workers must be positive")
        if args.job:
            target_names = args.job
        else:
            target_names = args.targets
        if not target_names:
            raise ValueError("give a preset target (a2..a6) or --job FILE")
        if not args.dry_run and not args.out:
            raise ValueError("--out DIR is required for real runs")
        binary = Path(args.binary)
        if not binary.is_absolute():
            binary = Path.cwd() / binary
        binary_error = preflight_binary(binary)
        if binary_error:
            raise ValueError(binary_error)
        out_dir = Path(args.out) if args.out else (Path("<out>")
                                                   if args.dry_run else None)
        used = set()
        plans = []
        for name in target_names:
            slug, job_path = resolve_target(name)
            if not job_path.is_file():
                raise ValueError(f"job file not found: {job_path}")
            slug = unique_slug(slug, used)
            plans.append(build_plan(slug, job_path, out_dir, binary,
                                    overrides, args.record, args.threads,
                                    args.workers))
        entries = []
        if args.fail_fast or args.workers == 1:
            stopped = False
            for plan in plans:
                if stopped:
                    entries.append({
                        "target": plan["target"], "job": plan["job"],
                        "status": "skipped", "returncode": None,
                        "csv": None, "record": None, "log": None,
                        "command": plan["command"],
                        "directory": str(plan["directory"])})
                    continue
                entry = execute_plan(plan, args.dry_run, args.fail_fast)
                entries.append(entry)
                if args.fail_fast and entry["status"] in (
                        "failed", "preflight-failed"):
                    stopped = True
        else:
            with concurrent.futures.ThreadPoolExecutor(
                    max_workers=args.workers) as pool:
                futures = [pool.submit(execute_plan, plan, args.dry_run,
                                       args.fail_fast) for plan in plans]
                entries = [future.result() for future in futures]
        ok = sum(1 for entry in entries if entry["status"] == "ok")
        failed = sum(1 for entry in entries
                     if entry["status"] in ("failed", "preflight-failed"))
        skipped = sum(1 for entry in entries if entry["status"] == "skipped")
        if args.dry_run:
            both = sum(1 for entry in entries
                       if entry["status"] == "preflight-failed")
            return 1 if both else 0
        if out_dir:
            out_dir.mkdir(parents=True, exist_ok=True)
            summary = {"binary": str(binary), "targets": entries}
            (out_dir / "summary.json").write_text(
                json.dumps(summary, indent=2, sort_keys=True) + "\n")
            print(f"summary: {ok} ok, {failed} failed, {skipped} skipped; "
                  f"wrote {out_dir / 'summary.json'}")
        return 0 if failed == 0 else 1
    except (OSError, ValueError) as exc:
        print(f"gausscode_run: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
