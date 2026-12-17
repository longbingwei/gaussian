"""Command-line interface for intrinsic CG energies and radii."""
import argparse
import csv
from dataclasses import asdict
import math
import os
from pathlib import Path
import sys

from .model import Interaction, DEFAULT_FORCES
from .observables import trap_function
from .solver import CUTOFF, solve_a6, solve_nalpha, solve_nucleus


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
    common.add_argument("--cutoff",type=float,default=CUTOFF,help="Relative overlap eigenvalue cutoff")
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


def write_levels(stream, levels, force, include_trap_function):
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
                estimate=trap_function(level.relative_energy_mev,level.h0_mev,int(level.channel=="P"))
                val=estimate if math.isfinite(estimate) else None
            row["k_power_cot_delta"]=val
        rows.append(row)
    writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)


def main():
    parser=arguments()
    args=parser.parse_args()
    if args.threads<1:
        parser.error("--threads must be positive")
    os.environ["OMP_NUM_THREADS"]=str(args.threads)
    try:
        force=Interaction(args.force,args.range_fm,args.strength,args.spin_strength)
        if args.system=="n-alpha":
            rows=solve_nalpha(args.omega0 or (.25,.35,.5,1.),force,args.channel,
                              args.levels,args.cutoff,args.alpha_shapes,args.core_shapes,
                              args.compact_shapes,args.relative_widths,991 if args.seed is None else args.seed)
        elif args.system=="a6":
            rows=solve_a6(args.omega0 or (.5,1.,2.,4.),force,args.levels,args.cutoff,
                          args.alpha_shapes,args.core_shapes,args.compact_shapes,
                          args.relative_widths,1669 if args.seed is None else args.seed)
        else:
            particles={"deuteron":2,"triton":3,"alpha":4}[args.system]
            rows=solve_nucleus(particles,args.omega0 or (0.,),
                               force,args.shapes,args.levels,args.cutoff,args.seed)
        if args.csv:
            with args.csv.open("w",newline="") as stream:
                write_levels(stream,rows,force,getattr(args,"trap_function",False))
        else:
            write_levels(sys.stdout,rows,force,getattr(args,"trap_function",False))
    except (ValueError,ArithmeticError,RuntimeError,OSError) as exc:
        parser.exit(2,f"fewbody-cg: {exc}\n")
    return 0
