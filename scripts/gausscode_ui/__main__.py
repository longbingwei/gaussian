"""Command-line entry point for the deuteron-first gausscode UI (R191).

Commands (see `gausscode_ui.py --help`):

  describe JOB [--no-probe] [--binary PATH]
      Show the dependency manifest and run command; for cgv2 jobs run
      `gausscode-cgv2 job JOB --check` and include its output verbatim.
  run JOB [--out DIR] [--force] [--binary PATH]
      Run the native job command into a run directory (default
      runs/<parent>-<stem>-<timestamp>/) with job/manifest snapshots, log
      and selected-column summary.
  deuteron new --set 0|1|2 [options] [--out JOB] [--force]
      Emit a deuteron force-set job from the committed template with the
      native default H0 pair targets and a dependency comment header
      (stdout if --out is omitted; does not run).
  interactive [--job BASE]
      Guided form over the deuteron template: defaults shown, Enter keeps,
      `?` help, `q` quit, probe review, change-field menu and run loop.

Exit codes: 0 = ok, 2 = any usage, dependency, preflight or run problem.
"""

import argparse
import sys
from pathlib import Path

from . import deps, deuteron, interactive, render, run
from .deps import UIError

EPILOG = """examples:
  ./scripts/gausscode_ui.py describe examples/force-sets/set0/deuteron.job
  ./scripts/gausscode_ui.py run examples/force-sets/set0/deuteron.job
  ./scripts/gausscode_ui.py deuteron new --set 1 --stop-at W1 --out /tmp/d.job
  ./scripts/gausscode_ui.py interactive
Relative job paths are tried against the current directory and then the
repository root; job-internal paths resolve against the repository root."""


def build_parser():
    parser = argparse.ArgumentParser(
        prog="gausscode_ui.py",
        description="Deuteron-first Python UI over the native gausscode "
                    "job commands (dependency manifest, preflight, run and "
                    "interactive form).",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", metavar="COMMAND")

    p_desc = sub.add_parser(
        "describe",
        help="show a job's dependencies and semantic preflight",
        description="Resolve and show every dependency of a deuteron job "
                    "file, the exact run command, and (for cgv2 jobs) the "
                    "output of `gausscode-cgv2 job JOB --check`. Writes "
                    "nothing.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_desc.add_argument("job", help="job file path")
    p_desc.add_argument("--no-probe", action="store_true",
                        help="skip the native job --check probe")
    p_desc.add_argument("--binary", help="native binary override")

    p_run = sub.add_parser(
        "run",
        help="run a deuteron job into a run directory",
        description="Run a deuteron job file through the native job command "
                    "into runs/<parent>-<stem>-<timestamp>/ (or --out DIR), "
                    "writing job.txt, manifest.txt, run.log, out.csv and "
                    "out.rec and printing the selected summary columns.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_run.add_argument("job", help="job file path")
    p_run.add_argument("--out", metavar="DIR",
                       help="exact run directory (default: "
                            "runs/<parent>-<stem>-<timestamp>/)")
    p_run.add_argument("--force", action="store_true",
                       help="overwrite an existing run directory")
    p_run.add_argument("--binary", help="native binary override")

    p_deut = sub.add_parser(
        "deuteron",
        help="deuteron job scaffolding",
        description="Deuteron-specific helpers (templates from "
                    "examples/force-sets/setN/deuteron.job).",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    deut_sub = p_deut.add_subparsers(dest="action", metavar="ACTION")
    p_new = deut_sub.add_parser(
        "new",
        help="write a deuteron force-set job with a dependency header",
        description="Start from the committed setN/deuteron.job template "
                    "(the A=2 schema flags come from the template), apply "
                    "overrides and emit the job with a commented dependency "
                    "manifest. With no target flags it queries the native "
                    "`gausscode-cgv2 defaults` for the set and writes those "
                    "H0 target keys (use --no-default-targets to keep the "
                    "template strengths). Does not run; `deuteron new --out` "
                    "writes a file (refuses to overwrite without --force), "
                    "otherwise prints to stdout.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_new.add_argument("--set", dest="set_number", choices=("0", "1", "2"),
                       default="0",
                       help="force set 0|1|2 (default 0)")
    p_new.add_argument("--inventory", help="inventory path override")
    p_new.add_argument("--basis", help="basis fixture path override")
    p_new.add_argument("--trap", help="trap hbar*w0 in MeV (job key omega0)")
    p_new.add_argument("--stop-at", choices=("H0", "W1", "W2"),
                       help="perturbation stop level")
    p_new.add_argument("--overlap-tolerance",
                       help="positive overlap tolerance")
    p_new.add_argument("--a", help="common H0 pair scattering length in fm")
    p_new.add_argument("--re", help="common H0 pair effective range in fm")
    p_new.add_argument("--R", help="fixed common H0 pair range in fm")
    p_new.add_argument("--singlet-a",
                       help="1S0 H0 pair scattering length in fm (Set 2)")
    p_new.add_argument("--singlet-re",
                       help="1S0 H0 pair effective range in fm (Set 2)")
    p_new.add_argument("--singlet-R",
                       help="1S0 H0 pair fixed range in fm (Set 2)")
    p_new.add_argument("--triplet-a",
                       help="3S1 H0 pair scattering length in fm (Set 2)")
    p_new.add_argument("--triplet-re",
                       help="3S1 H0 pair effective range in fm (Set 2)")
    p_new.add_argument("--triplet-R",
                       help="3S1 H0 pair fixed range in fm (Set 2)")
    p_new.add_argument("--no-default-targets", action="store_true",
                       help="keep the template strengths (skip the native "
                            "default H0 pair targets query; no binary needed)")
    p_new.add_argument("--binary", help="native binary override for defaults")
    p_new.add_argument("--out", metavar="JOB", help="job file to write")
    p_new.add_argument("--force", action="store_true",
                       help="overwrite an existing --out file")

    p_int = sub.add_parser(
        "interactive",
        help="guided deuteron form with defaults, review and run loop",
        description="Interactive deuteron wizard. Each field shows its "
                    "default; Enter keeps it, ? shows help, q quits. The "
                    "review runs job --check and a failed probe returns to "
                    "the change-field menu. The generated job is written to "
                    "<run dir>/job.txt.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_int.add_argument("--job", metavar="BASE",
                       help="base job to edit (default: set0 deuteron "
                            "template)")
    p_int.add_argument("--force", action="store_true",
                       help="overwrite an existing run directory")
    p_int.add_argument("--binary", help="native binary override")
    return parser, p_deut


def _cmd_describe(args):
    plan = deps.inspect_job(args.job, binary=args.binary,
                            probe=not args.no_probe)
    print(render.render_manifest(plan, compact=True), end="")
    return 0 if plan.ok else 2


def _cmd_run(args):
    result = run.run_job(args.job, out_dir=args.out, force=args.force,
                         binary=args.binary)
    print(render.format_run_result(result), end="")
    return 0 if result.ok else 2


def _cmd_new(args):
    try:
        set_number = deuteron.validate_set(args.set_number)
        trap = (deuteron.validate_trap(args.trap)
                if args.trap is not None else None)
        stop_at = (deuteron.validate_stop_at(args.stop_at)
                   if args.stop_at is not None else None)
        tolerance = (deuteron.validate_tolerance(args.overlap_tolerance)
                     if args.overlap_tolerance is not None else None)
        targets = {
            name: (deuteron.validate_target(value) or None)
            for name, value in (
                ("a", args.a), ("re", args.re), ("R", args.R),
                ("singlet_a", args.singlet_a),
                ("singlet_re", args.singlet_re),
                ("singlet_R", args.singlet_R),
                ("triplet_a", args.triplet_a),
                ("triplet_re", args.triplet_re),
                ("triplet_R", args.triplet_R))
            if value is not None
        }
    except ValueError as exc:
        raise UIError(str(exc))
    if tolerance == "":
        raise UIError("overlap-tolerance must be a positive number")
    explicit_targets = any(
        value is not None for value in (
            args.a, args.re, args.R, args.singlet_a, args.singlet_re,
            args.singlet_R, args.triplet_a, args.triplet_re, args.triplet_R))
    values = deuteron.new_values(
        set_number, inventory=args.inventory, basis=args.basis,
        trap=trap, stop_at=stop_at, overlap_tolerance=tolerance, **targets)
    if not explicit_targets and not args.no_default_targets:
        defaults = deuteron.native_default_targets(
            args.binary, set_number,
            extra_hint="or pass --no-default-targets to keep the template "
                       "strengths")
        for attr, value in defaults.items():
            values[deuteron.TARGET_JOB_KEYS[attr]] = value
    template = deuteron.template_path(set_number)
    base_plan = deps.build_plan(values, None, "generated job", probe=False)
    text = (render.dependency_header(base_plan, template=template)
            + deuteron.job_body(values))
    if args.out is None:
        print(text, end="")
        return 0
    out = Path(args.out)
    if not out.is_absolute():
        out = Path.cwd() / out
    if out.exists() and not args.force:
        raise UIError(
            f"job file already exists: {out} (use --force to overwrite)")
    if out.exists() and out.is_dir():
        raise UIError(f"job output path is a directory: {out}")
    try:
        out.write_text(text)
    except OSError as exc:
        raise UIError(f"cannot write {out}: {exc}")
    print(f"wrote {out}")
    launcher = Path(__file__).resolve().parents[1] / "gausscode_ui.py"
    launcher_text = ("./scripts/gausscode_ui.py"
                     if Path.cwd().resolve() == deps.ROOT
                     else str(launcher))
    print(f"next: {launcher_text} describe {deps.display_path(out)}")
    return 0


def main(argv=None):
    parser, p_deut = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command is None:
            parser.print_help(sys.stderr)
            return 2
        if args.command == "describe":
            return _cmd_describe(args)
        if args.command == "run":
            return _cmd_run(args)
        if args.command == "deuteron":
            if args.action is None:
                p_deut.print_help(sys.stderr)
                return 2
            if args.action == "new":
                return _cmd_new(args)
            parser.error(f"unknown deuteron action '{args.action}'")
        if args.command == "interactive":
            return interactive.run_interactive(
                base_job=args.job, binary=args.binary, force=args.force)
        parser.error(f"unknown command '{args.command}'")
    except UIError as exc:
        print(f"gausscode_ui: {exc}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
