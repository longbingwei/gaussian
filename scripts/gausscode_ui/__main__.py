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
  a3 new --set 0|1|2 [options] [--out JOB] [--force]
      Emit an A=3 (3n/3H/3He/3p) force-set job with Z (two_mt), L/S/J/T
      sector, native default H0 pair targets and a dependency comment
      header.
  a3 interactive [--job BASE]
      Guided A=3 form over the triton templates with Z/L/S/J/T and H0
      target fields, review and run loop.
  basis list|check|create|import|refresh ...
      Discover and check committed realistic/example and native basis
      fixtures, and create/import/refresh native bases with `gausscode
      basis` under build/basis.

Exit codes: 0 = ok, 2 = any usage, dependency, preflight or run problem.
"""

import argparse
import sys
from pathlib import Path

from . import (a3, basis, deps, deuteron, interactive, manybody, render,
               run)
from .deps import UIError

EPILOG = """examples:
  ./scripts/gausscode_ui.py describe examples/force-sets/set0/deuteron.job
  ./scripts/gausscode_ui.py run examples/force-sets/set0/deuteron.job
  ./scripts/gausscode_ui.py deuteron new --set 1 --stop-at W1 --out /tmp/d.job
  ./scripts/gausscode_ui.py interactive
  ./scripts/gausscode_ui.py a3 new --set 0 --z 2 --s 3/2 --t 1/2
  ./scripts/gausscode_ui.py a3 new --set 0 --z 0 --l 1 --s 1/2 --t 3/2
  ./scripts/gausscode_ui.py a3 interactive
  ./scripts/gausscode_ui.py basis list
  ./scripts/gausscode_ui.py basis create deuteron --shapes 12
  ./scripts/gausscode_ui.py basis create triton --orbital-l 1 \
      --sector 1,1,1,1,-1 --out build/basis/triton_l1.txt
  ./scripts/gausscode_ui.py basis import triton --widths FILE \
      --out build/basis/triton_import.txt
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
                       help="perturbation stop level (default H0)")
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
        help="guided form (deuteron default, optional A=3) with run loop",
        description="Interactive wizard. The first prompt selects the "
                    "system: deuteron (A=2, default) or a3 (A=3 "
                    "triton/3He/3n/3p); "
                    "the form then shows the chosen system's fields. Each "
                    "field shows its default; Enter keeps it, ? shows help, "
                    "q quits. The review runs job --check and a failed probe "
                    "returns to the change-field menu. The generated job is "
                    "written to <run dir>/job.txt.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_int.add_argument("--job", metavar="BASE",
                       help="base deuteron or triton job to edit (default: "
                            "set0 deuteron template)")
    p_int.add_argument("--force", action="store_true",
                       help="overwrite an existing run directory")
    p_int.add_argument("--binary", help="native binary override")

    p_a3 = sub.add_parser(
        "a3",
        help="A=3 (3n/3H/3He/3p) job scaffolding and interactive form",
        description="A=3 helpers over the committed setN/triton.job "
                    "templates and setN/setN.inv inventories; Z=0..3 "
                    "selects 3n/3H/3He/3p via two_mt=2Z-3 (Z=0/3 require "
                    "T=3/2), and L=0..2, S=1/2|3/2, J=1/2..7/2, T=1/2|3/2 "
                    "select the explicit H0 reference sector.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    a3_sub = p_a3.add_subparsers(dest="action", metavar="ACTION")
    p_a3_new = a3_sub.add_parser(
        "new",
        help="write an A=3 force-set job with a dependency header",
        description="Start from the committed setN/triton.job template, "
                    "apply Z/L/S/J/T, target and other overrides, and emit "
                    "the job with a commented dependency manifest. Defaults: "
                    "Z=1 (3H), L=0, S=1/2, J=L+S=1/2, T=1/2 (T defaults to "
                    "3/2 when Z=0 or 3); with no target flags it queries "
                    "native defaults unless --no-default-targets is given. "
                    "Writes `sector` and `two_mt` explicitly.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_a3_new.add_argument("--set", dest="set_number", choices=("0", "1", "2"),
                          default="0",
                          help="force set 0|1|2 (default 0)")
    p_a3_new.add_argument("--inventory", help="inventory path override")
    p_a3_new.add_argument("--basis", help="basis fixture path override")
    p_a3_new.add_argument("--trap",
                          help="trap hbar*w0 in MeV (job key omega0)")
    p_a3_new.add_argument("--stop-at", choices=("H0", "W1", "W2"),
                          help="perturbation stop level (default H0)")
    p_a3_new.add_argument("--overlap-tolerance",
                          help="positive overlap tolerance")
    p_a3_new.add_argument("--z", help="protons Z=0 (3n), 1 (3H), 2 (3He) "
                                     "or 3 (3p) (default 1; writes "
                                     "two_mt = 2Z-3; Z=0/3 need T=3/2)")
    p_a3_new.add_argument("--l", help="orbital L=0, 1 or 2 (default 0; "
                                     "L>0 needs a basis with directions)")
    p_a3_new.add_argument("--s", help="total spin S=1/2 or 3/2 (default 1/2)")
    p_a3_new.add_argument("--j", help="total angular momentum J=1/2, 3/2, "
                                     "5/2 or 7/2 (default stretched J=L+S)")
    p_a3_new.add_argument("--t", help="total isospin T=1/2 or 3/2 (default "
                                     "1/2, or 3/2 when Z=0/3)")
    for option, label in (
            ("--h0-3nf", "H0 3NF"), ("--h0-4nf", "H0 4NF"),
            ("--w1-3nf", "W1 3NF"), ("--w1-4nf", "W1 4NF")):
        p_a3_new.add_argument(
            option, metavar="KAPPA,STRENGTH|none",
            help=f"{label} override (kappa_fm2,strength_MeV) or none to "
                 "disable; unspecified terms follow the inventory")
    p_a3_new.add_argument("--a", help="common H0 pair scattering length in fm")
    p_a3_new.add_argument("--re",
                          help="common H0 pair effective range in fm")
    p_a3_new.add_argument("--R", help="fixed common H0 pair range in fm")
    p_a3_new.add_argument("--singlet-a",
                          help="1S0 H0 pair scattering length in fm (Set 2)")
    p_a3_new.add_argument("--singlet-re",
                          help="1S0 H0 pair effective range in fm (Set 2)")
    p_a3_new.add_argument("--singlet-R",
                          help="1S0 H0 pair fixed range in fm (Set 2)")
    p_a3_new.add_argument("--triplet-a",
                          help="3S1 H0 pair scattering length in fm (Set 2)")
    p_a3_new.add_argument("--triplet-re",
                          help="3S1 H0 pair effective range in fm (Set 2)")
    p_a3_new.add_argument("--triplet-R",
                          help="3S1 H0 pair fixed range in fm (Set 2)")
    p_a3_new.add_argument("--no-default-targets", action="store_true",
                          help="keep the template strengths (skip the native "
                               "default H0 pair targets query; no binary "
                               "needed)")
    p_a3_new.add_argument("--binary",
                          help="native binary override for defaults")
    p_a3_new.add_argument("--out", metavar="JOB", help="job file to write")
    p_a3_new.add_argument("--force", action="store_true",
                          help="overwrite an existing --out file")

    p_a3_int = a3_sub.add_parser(
        "interactive",
        help="guided A=3 form with defaults, review and run loop",
        description="Interactive A=3 (3n/3H/3He/3p) wizard over the setN "
                    "triton templates. Fields include Z (protons), L "
                    "(orbital 0..2), S (total spin), J (total angular "
                    "momentum), T (isospin), H0 targets, trap, stop level "
                    "and run directory.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p_a3_int.add_argument("--job", metavar="BASE",
                          help="base A=3 job to edit (system = triton)")
    p_a3_int.add_argument("--force", action="store_true",
                          help="overwrite an existing run directory")
    p_a3_int.add_argument("--binary", help="native binary override")

    p_basis = sub.add_parser(
        "basis",
        help="list, check, create, import and refresh native basis fixtures",
        description="Discover committed realistic/example fixtures and "
                    "native-generated bases, check them, or create/import/"
                    "refresh a fixture with native `gausscode basis`.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    basis_sub = p_basis.add_subparsers(dest="basis_action", metavar="ACTION")

    p_basis_list = basis_sub.add_parser(
        "list", help="list committed and generated basis fixtures",
        description="List committed realistic bases, committed force-set "
                    "example fixtures and native-generated bases in --dir "
                    "(default build/basis); --all also lists read-only "
                    "legacy CTest fixtures. Only paths, sizes and SHA-256 "
                    "hashes are inspected.")
    p_basis_list.add_argument("--dir", metavar="DIR",
                              help="native basis directory (default: "
                                   "build/basis)")
    p_basis_list.add_argument("--all", action="store_true",
                              help="also list legacy build/fixtures sets")
    p_basis_list.add_argument("--full-hash", action="store_true",
                              help="show full SHA-256 hashes")
    p_basis_list.add_argument("--no-hash", action="store_true",
                              help="skip SHA-256 hashing (faster with --all)")

    p_basis_check = basis_sub.add_parser(
        "check", help="check the native binary and basis fixtures",
        description="Check the native `gausscode` binary, committed realistic/"
                    "example fixtures, and an optional native basis (SYSTEM "
                    "or --out). Missing inputs exit 2.")
    p_basis_check.add_argument("system", nargs="?", choices=basis.SYSTEMS,
                               help="check this system's native basis")
    p_basis_check.add_argument("--out", metavar="FILE",
                               help="check this fixture file")
    p_basis_check.add_argument("--dir", metavar="DIR",
                               help="native basis directory (default: "
                                    "build/basis)")
    p_basis_check.add_argument("--binary", help="native binary override")

    for action, help_text in (
            ("create", "create a native basis fixture with gausscode basis"),
            ("refresh", "refresh an existing native basis fixture")):
        p = basis_sub.add_parser(
            action, help=help_text,
            description="Run native `gausscode basis SYSTEM --out FILE` "
                        "(default build/basis/<system>.txt). Native basis "
                        "options such as --kind/--shapes/--seed/--traps/"
                        "--orbital-l/--sector are forwarded verbatim after "
                        "the UI options; relative paths inside them resolve "
                        "against the repository root.")
        p.add_argument("system", choices=basis.SYSTEMS,
                       help="basis system")
        p.add_argument("--out", metavar="FILE",
                       help="output fixture path (default: "
                            "build/basis/<system>.txt)")
        p.add_argument("--dir", metavar="DIR",
                       help="native basis directory for the default output")
        p.add_argument("--binary", help="native binary override")
        p.add_argument("--orbital-l", choices=("0", "1", "2"),
                       help="generate L>0 trial directions/sector support "
                            "(forwarded to gausscode basis)")
        p.add_argument("--sector", metavar="L,twoS,twoJ,twoT,parity",
                       help="sector line to write (forwarded to gausscode "
                            "basis)")
    p_basis_import = basis_sub.add_parser(
        "import",
        help="import a basis fixture with gausscode basis import",
        description="Run native `gausscode basis import SYSTEM --out FILE` "
                    "(default build/basis/<system>.txt), passing --widths "
                    "and optional native import options (--directions, "
                    "--sector, --l1-widths/--l1-directions, "
                    "--l2-widths/--l2-directions, --kind, ...); relative "
                    "paths inside forwarded options resolve against the "
                    "repository root.")
    p_basis_import.add_argument("system", choices=basis.SYSTEMS,
                                help="basis system")
    p_basis_import.add_argument("--out", metavar="FILE",
                                help="output fixture path (default: "
                                     "build/basis/<system>.txt)")
    p_basis_import.add_argument("--dir", metavar="DIR",
                                help="native basis directory for the "
                                     "default output")
    p_basis_import.add_argument("--binary", help="native binary override")
    p_basis_import.add_argument("--widths", metavar="FILE", required=True,
                                help="widths file (forwarded to gausscode "
                                     "basis import)")
    return parser, p_deut, p_basis, p_a3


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


def _cmd_new(args, form=deuteron, extra_values=None,
             many_body_overrides=None):
    try:
        set_number = form.validate_set(args.set_number)
        trap = (form.validate_trap(args.trap)
                if args.trap is not None else None)
        stop_at = (form.validate_stop_at(args.stop_at)
                   if args.stop_at is not None else None)
        tolerance = (form.validate_tolerance(args.overlap_tolerance)
                     if args.overlap_tolerance is not None else None)
        targets = {
            name: (form.validate_target(value) or None)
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
    kwargs = dict(
        inventory=args.inventory, basis=args.basis, trap=trap,
        stop_at=stop_at, overlap_tolerance=tolerance, **targets)
    if extra_values:
        kwargs.update(extra_values)
    values = form.new_values(set_number, **kwargs)
    if many_body_overrides:
        values = manybody.apply_cli_overrides(
            values, many_body_overrides, binary_arg=args.binary)
    if not explicit_targets and not args.no_default_targets:
        defaults = form.native_default_targets(
            args.binary, set_number,
            extra_hint="or pass --no-default-targets to keep the template "
                       "strengths")
        for attr, value in defaults.items():
            values[form.TARGET_JOB_KEYS[attr]] = value
    template = form.template_path(set_number)
    base_plan = deps.build_plan(values, None, "generated job", probe=False)
    text = (render.dependency_header(
        base_plan, template=template,
        label=getattr(form, "HEADER_LABEL", "deuteron"))
        + form.job_body(values))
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


def _cmd_a3_new(args):
    try:
        z = a3.validate_z(args.z if args.z is not None else "1")
        l = a3.validate_l(args.l if args.l is not None else "0")
        s = a3.validate_s(args.s if args.s is not None else "1/2")
        j = (a3.validate_j(args.j) if args.j is not None
             else a3.stretched_j(l, s))
        if args.t is not None:
            t = a3.validate_t(args.t)
        else:
            t = "3/2" if z in ("0", "3") else "1/2"
        a3.sector_values_from_fields(z, l, s, j, t)
        many_body = {}
        for attr, value in (
                ("h0_three_nf", args.h0_3nf),
                ("h0_four_nf", args.h0_4nf),
                ("w1_three_nf", args.w1_3nf),
                ("w1_four_nf", args.w1_4nf)):
            if value is not None:
                many_body[attr] = manybody.validate_value(value)
    except ValueError as exc:
        raise UIError(str(exc))
    return _cmd_new(args, form=a3,
                    extra_values={"z": z, "l": l, "s": s, "j": j, "t": t},
                    many_body_overrides=many_body)


def _cmd_basis(args, extras):
    if args.basis_action == "list":
        print(basis.list_text(args.dir, args.all, args.full_hash,
                              args.no_hash), end="")
        return 0
    if args.basis_action == "check":
        code, text = basis.check_text(
            system=args.system, out_arg=args.out, dir_arg=args.dir,
            binary=args.binary)
        print(text, end="")
        return code
    if args.basis_action == "import":
        native_args = ["--widths", args.widths] + list(extras)
        result = basis.import_basis(
            args.system, out_arg=args.out, dir_arg=args.dir,
            binary=args.binary, native_args=native_args)
        if result.output:
            print(result.output)
        print(basis.format_generated(result), end="")
        return 0
    refresh = args.basis_action == "refresh"
    native_args = list(extras)
    if getattr(args, "orbital_l", None) is not None:
        native_args.extend(["--orbital-l", args.orbital_l])
    if getattr(args, "sector", None) is not None:
        native_args.extend(["--sector", args.sector])
    result = basis.generate_basis(
        args.system, out_arg=args.out, dir_arg=args.dir, binary=args.binary,
        refresh=refresh, native_args=native_args)
    if result.output:
        print(result.output)
    print(basis.format_generated(result, refresh=refresh), end="")
    return 0


def main(argv=None):
    parser, p_deut, p_basis, p_a3 = build_parser()
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    forward_native = (len(raw_argv) >= 2 and raw_argv[0] == "basis" and
                      raw_argv[1] in ("create", "refresh", "import"))
    if forward_native:
        args, extras = parser.parse_known_args(raw_argv)
    else:
        args = parser.parse_args(raw_argv)
        extras = []
    try:
        if args.command is None:
            parser.print_help(sys.stderr)
            return 2
        if args.command == "basis":
            if args.basis_action is None:
                p_basis.print_help(sys.stderr)
                return 2
            return _cmd_basis(args, extras)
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
                base_job=args.job, binary=args.binary, force=args.force,
                prompt_system=True)
        if args.command == "a3":
            if args.action is None:
                p_a3.print_help(sys.stderr)
                return 2
            if args.action == "new":
                return _cmd_a3_new(args)
            if args.action == "interactive":
                return interactive.run_interactive(
                    base_job=args.job, binary=args.binary, force=args.force,
                    form=a3)
            parser.error(f"unknown a3 action '{args.action}'")
        parser.error(f"unknown command '{args.command}'")
    except UIError as exc:
        print(f"gausscode_ui: {exc}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
