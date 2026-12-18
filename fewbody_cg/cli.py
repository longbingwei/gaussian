"""Command-line interface for intrinsic CG energies and radii."""
import argparse
import csv
from dataclasses import asdict
import math
import os
from pathlib import Path
import sys

from .jobfile import JobFile, parse_num_list, phys_const_from_job
from .model import Interaction, DEFAULT_FORCES
from .observables import trap_function
from .physconst import DEFAULT_PHYS_CONST
from .solver import OVERLAP_TOLERANCE, solve_a6, solve_nalpha, solve_nucleus

# Job keys: understood by this front-end, constants, and the native-only set
# (warned about once when present in a job given to the Python front-end).
_PY_KEYS = ("system", "omega0", "levels", "overlap_tolerance", "force",
            "range", "strength", "spin_strength", "shapes", "seed",
            "channel", "alpha_shapes", "core_shapes", "compact_shapes",
            "relative_widths", "threads", "csv", "trap_function")
_NATIVE_KEYS = ("basis", "term", "eigensolver", "lanczos_tol",
                "lanczos_restarts", "max_memory_gb", "record", "profile")
_PHYS_KEYS = ("hbarC", "mN", "massN", "mpi", "massPi", "gA", "fpi",
              "massP", "r_proton", "r2_neutron")


def cluster_options(command, *, core, compact, relative):
    command.add_argument("--alpha-shapes",type=int,default=620)
    command.add_argument("--core-shapes",type=int,default=core)
    command.add_argument("--compact-shapes",type=int,default=compact)
    command.add_argument("--relative-widths",type=int,default=relative,
                         help="Widths per relative coordinate")


def arguments():
    parser = argparse.ArgumentParser(
        prog="fewbody-cg",description="Full intrinsic CG diagonalization (MeV, fm).")
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--omega0",nargs="+",type=float,metavar="MEV",
                        help="One or more hbar*omega0 values")
    common.add_argument("--force",choices=DEFAULT_FORCES,default="separable")
    common.add_argument("--range",dest="range_fm",type=float,metavar="FM")
    common.add_argument("--strength",type=float,metavar="MEV")
    common.add_argument("--spin-strength",type=float,metavar="MEV")
    common.add_argument("--seed",type=int)
    common.add_argument("--levels",type=int,default=1,help="Number of Ritz levels per computed channel")
    common.add_argument("--overlap-tolerance",type=float,default=OVERLAP_TOLERANCE,help="Relative overlap eigenvalue tolerance")
    common.add_argument("--threads",type=int,default=min(os.cpu_count() or 1,8),
                        help="OpenMP threads for matrix assembly")
    common.add_argument("--csv",type=Path,metavar="PATH",help="Write results to PATH instead of stdout")
    subcommands=parser.add_subparsers(dest="system",required=True)
    for name,description in (("deuteron","2H, L=0"),("triton","3H, L=0"),("alpha","4He, L=0")):
        command=subcommands.add_parser(name,parents=[common],help=description)
        command.add_argument("--shapes",type=int,help="Number of Gaussian widths")
    command=subcommands.add_parser("n-alpha",parents=[common],help="Trapped n+alpha in S and P waves")
    command.add_argument("--channel",choices=("S","P","both"),default="both")
    cluster_options(command,core=28,compact=800,relative=26)
    command.add_argument("--trap-function",action="store_true",
                         help="Add the raw weak-trap effective-range function for positive relative energies")
    command=subcommands.add_parser("a6",parents=[common],help="Trapped A=6, L=0 with SU(4) spatial symmetry [42]")
    cluster_options(command,core=8,compact=200,relative=5)
    return parser


def write_levels(stream, levels, force, include_trap_function,
                 physconst=DEFAULT_PHYS_CONST):
    """Write one CSV row per Level with the force parameters and optional trap inversion.

    Columns are the Level fields in declaration order, then force kind,
    range_fm, strength_mev, spin_mev ([eq:local-force],
    [eq:separable-force]), and, with include_trap_function, the weak-trap
    estimate k_power_cot_delta ([eq:trap-function]).
    """
    rows=[]
    for level in levels:
        row=asdict(level)
        row.update(force=force.kind,range_fm=force.range_fm,
                   strength_mev=force.strength_mev,spin_mev=force.spin_mev)
        if include_trap_function:
            val=None
            if level.relative_energy_mev>0:
                # The weak-trap expression may have a pole at a trap eigenvalue.
                estimate=trap_function(level.relative_energy_mev,level.h0_mev,int(level.channel=="P"),physconst)
                val=estimate if math.isfinite(estimate) else None
            row["k_power_cot_delta"]=val
        rows.append(row)
    writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)


def solve_system(system, *, omega0, force, levels, overlap_tolerance,
                 shapes=None, seed=None, channel="both", alpha_shapes=620,
                 core_shapes=28, compact_shapes=800, relative_widths=26,
                 physconst=DEFAULT_PHYS_CONST):
    if system=="n-alpha":
        return solve_nalpha(omega0 or (.25,.35,.5,1.),force,channel,
                            levels,overlap_tolerance,alpha_shapes,core_shapes,
                            compact_shapes,relative_widths,
                            991 if seed is None else seed,physconst)
    if system=="a6":
        return solve_a6(omega0 or (.5,1.,2.,4.),force,levels,overlap_tolerance,
                        alpha_shapes,core_shapes,compact_shapes,
                        relative_widths,1669 if seed is None else seed,physconst)
    particles={"deuteron":2,"triton":3,"alpha":4}[system]
    return solve_nucleus(particles,omega0 or (0.,),force,shapes,levels,
                         overlap_tolerance,seed,physconst)


def run(args):
    if args.threads<1:
        raise ValueError("--threads must be positive")
    os.environ["OMP_NUM_THREADS"]=str(args.threads)
    force=Interaction(args.force,args.range_fm,args.strength,args.spin_strength)
    trap=bool(getattr(args,"trap_function",False))
    rows=solve_system(args.system,omega0=args.omega0,force=force,
                      levels=args.levels,overlap_tolerance=args.overlap_tolerance,
                      shapes=getattr(args,"shapes",None),seed=args.seed,
                      channel=getattr(args,"channel","both"),
                      alpha_shapes=getattr(args,"alpha_shapes",620),
                      core_shapes=getattr(args,"core_shapes",28),
                      compact_shapes=getattr(args,"compact_shapes",800),
                      relative_widths=getattr(args,"relative_widths",26),
                      physconst=args.physconst)
    if args.csv:
        with Path(args.csv).open("w",newline="") as stream:
            write_levels(stream,rows,force,trap,args.physconst)
    else:
        write_levels(sys.stdout,rows,force,trap,args.physconst)


def job_arguments(tokens):
    """Build the CLI arguments from a job file and key=value overrides."""
    job=JobFile()
    if not job.load_cli(tokens):
        return None
    known=set(_PY_KEYS)|set(_PHYS_KEYS)|set(_NATIVE_KEYS)
    for key in job.all():
        if key in _NATIVE_KEYS:
            print(f"fewbody-cg: warning: job key '{key}' is not used by the Python front-end",
                  file=sys.stderr)
        elif key not in known:
            print(f"fewbody-cg: warning: unknown job key '{key}'", file=sys.stderr)
    if not job.has("system"):
        raise ValueError("the job requires the key 'system'")
    system=job.get("system","")
    if system not in ("deuteron","triton","alpha","n-alpha","a6"):
        raise ValueError(f"unknown system '{system}'")
    return argparse.Namespace(
        system=system,
        omega0=parse_num_list(job.get("omega0")) if job.has("omega0") else None,
        force=job.get("force","separable"),
        range_fm=job.get_double("range",None) if job.has("range") else None,
        strength=job.get_double("strength",None) if job.has("strength") else None,
        spin_strength=job.get_double("spin_strength",None) if job.has("spin_strength") else None,
        seed=job.get_int("seed",None) if job.has("seed") else None,
        levels=job.get_int("levels",1),
        overlap_tolerance=job.get_double("overlap_tolerance",OVERLAP_TOLERANCE),
        threads=job.get_int("threads",min(os.cpu_count() or 1,8)),
        csv=Path(job.get("csv")) if job.has("csv") else None,
        shapes=job.get_int("shapes",None) if job.has("shapes") else None,
        channel=job.get("channel","both"),
        alpha_shapes=job.get_int("alpha_shapes",620),
        core_shapes=job.get_int("core_shapes",8 if system=="a6" else 28),
        compact_shapes=job.get_int("compact_shapes",200 if system=="a6" else 800),
        relative_widths=job.get_int("relative_widths",5 if system=="a6" else 26),
        trap_function=job.flag("trap_function",False),
        physconst=phys_const_from_job(job))


def main():
    if len(sys.argv)>1 and sys.argv[1]=="job":
        try:
            args=job_arguments(sys.argv[2:])
            if args is None:
                return 2
            run(args)
        except (ValueError,ArithmeticError,RuntimeError,OSError) as exc:
            print(f"fewbody-cg: {exc}",file=sys.stderr)
            return 2
        return 0
    parser=arguments()
    args=parser.parse_args()
    args.physconst=DEFAULT_PHYS_CONST
    if args.threads<1:
        parser.error("--threads must be positive")
    try:
        run(args)
    except (ValueError,ArithmeticError,RuntimeError,OSError) as exc:
        parser.exit(2,f"fewbody-cg: {exc}\n")
    return 0
