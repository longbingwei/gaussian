#!/usr/bin/env python3
"""Check the n-alpha harmonic-trap benchmark (primary, radial, nested bases)."""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np

from common import (ROOT, BenchmarkFailure, read_doc_csv_block,
                    read_csv_rows, run_checked)

MASS_N = 938.91799983344
DEFORMED_GRID = (0.1, 0.35, 0.9, 1.8, 3.5, 7.0, 14.0, 26.0, 48.0)
DOC = ROOT / "examples" / "benchmarks" / "n_alpha_HO_Benchmarks.txt"


def build_basis(work: Path):
    sys.path.insert(0, str(ROOT / "legacy"))
    sys.path.insert(0, str(ROOT / "legacy" / "scripts"))
    from fewbody_cg import Interaction
    from fewbody_cg.physconst import PhysConst
    from fewbody_cg.basis import (cluster_basis, cluster_pair_sources,
                                  compact_basis)
    from fewbody_cg.solver import cluster_core
    import export_basis as eb

    pc = PhysConst(mass_n=MASS_N)
    force = Interaction("separable")
    core, _ = cluster_core((0.25, 0.35, 0.50, 1.0), force, 620, 28, 1e-11,
                           physconst=pc)
    alpha = compact_basis(4, 620, 817, force, pc)
    primary_traps = [float(row["hbar_omega0_MeV"])
                     for row in read_doc_csv_block(DOC,
                                                   "n_alpha_separable_levels.csv")
                     if float(row["hbar_omega0_MeV"]) > 0]
    radial_traps = []
    for row in read_doc_csv_block(DOC, "n_alpha_trap_phase_points.csv"):
        value = float(row["hbar_omega0_MeV"])
        if value not in radial_traps:
            radial_traps.append(value)

    def write_fixture(path: Path, basis, traps, name: str) -> None:
        eb.write_fixture(
            path, system="n-alpha", particles=5, channel="both",
            force=force, kernel_force=force, basis=basis,
            traps=traps, levels=1, overlap_tolerance=1e-11,
            diagonal_floor=0.0, expected_rows=[],
            perm_weights=eb.perm_weights(5), alpha_basis=alpha,
            comments=[f"benchmark n_alpha_HO_Benchmarks {name}"],
            physconst=pc,
        )

    fixtures = {}
    for tag, ncore, ndeformed, ncompact in (
            ("small", 16, 4, 320),
            ("medium", 21, 6, 580),
            ("large", 28, 8, 800),
    ):
        relative = cluster_basis(core[:ncore], np.geomspace(.005, 60., 26), pc)
        deformed = cluster_pair_sources(core[:ndeformed], DEFORMED_GRID,
                                        force, pc)
        compact = compact_basis(5, ncompact, 991, force, pc)
        basis = tuple(np.concatenate(part)
                      for part in zip(relative, deformed, compact))
        path = work / f"nalpha_{tag}.txt"
        write_fixture(path, basis, primary_traps, tag)
        fixtures[tag] = path

    alpha_path = work / "alpha_620.txt"
    eb.write_fixture(
        alpha_path, system="alpha", particles=4, channel="0",
        force=force, kernel_force=force, basis=alpha, traps=[0.0],
        levels=1, overlap_tolerance=1e-11, diagonal_floor=0.0,
        expected_rows=[], perm_weights=eb.perm_weights(4),
        comments=["benchmark n_alpha_HO_Benchmarks alpha"],
        physconst=pc,
    )
    return fixtures, alpha_path, radial_traps


def run_job(binary: Path, work: Path, tag: str, system: str,
            fixture: Path, csv_path: Path, *, omega0: str | None = None,
            levels: int = 1) -> list[dict[str, str]]:
    job = work / f"{tag}.job"
    lines = [
        f"system = {system}",
        f"basis = {fixture}",
        f"levels = {levels}",
        "overlap_tolerance = 1e-11",
        f"mN = {MASS_N:.17g}",
        f"csv = {csv_path}",
    ]
    if system == "n-alpha":
        lines.append("channel = both")
    if omega0 is not None:
        lines.append(f"omega0 = {omega0}")
    job.write_text("\n".join(lines) + "\n")
    run_checked([binary, "job", job])
    return read_csv_rows(csv_path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path,
                        default=ROOT / "build" / "legacy" / "gausscode")
    parser.add_argument("--max-free-alpha-mev", type=float, default=1e-8)
    parser.add_argument("--max-primary-mev", type=float, default=1e-7)
    parser.add_argument("--max-radial-mev", type=float, default=1e-6)
    parser.add_argument("--max-nested-mev", type=float, default=1e-7)
    args = parser.parse_args()
    if not args.binary.is_file():
        print(f"benchmark: FAIL: missing binary {args.binary}")
        return 1

    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="gausscode_bench_na_") as tmp:
        work = Path(tmp)
        try:
            fixtures, alpha_path, radial_traps = build_basis(work)
        except Exception as exc:
            print(f"benchmark: FAIL: basis construction: {exc}")
            return 1

        # Free alpha.
        try:
            alpha_rows = run_job(args.binary, work, "alpha", "alpha",
                                 alpha_path, work / "alpha.csv")
            alpha_energy = float(alpha_rows[0]["energy_mev"])
            alpha_ref = -28.840034144
            print(f"free alpha: {alpha_energy:.12f} MeV "
                  f"ref={alpha_ref:.12f} delta={alpha_energy - alpha_ref:+.3e}")
            if abs(alpha_energy - alpha_ref) > args.max_free_alpha_mev:
                failures.append("free alpha exceeds tolerance")
        except (BenchmarkFailure, KeyError, ValueError) as exc:
            failures.append(f"free alpha: {exc}")
            print(f"free alpha: FAIL ({exc})")

        # Primary S/P table.
        try:
            large_rows = run_job(args.binary, work, "large", "n-alpha",
                                 fixtures["large"], work / "large.csv")
            by = {(round(float(r["h0_mev"]), 8), r["channel"]):
                  float(r["energy_mev"]) for r in large_rows}
            rel = {(round(float(r["h0_mev"]), 8), r["channel"]):
                   float(r["relative_energy_mev"]) for r in large_rows}
            max_e = 0.0
            max_rel = 0.0
            for row in read_doc_csv_block(DOC, "n_alpha_separable_levels.csv"):
                h = float(row["hbar_omega0_MeV"])
                if h <= 0:
                    continue
                for channel, ecol, rcol in (
                        ("S", "S_CG_MeV", "S_minus_alpha_CG_MeV"),
                        ("P", "P_CG_MeV", "P_minus_alpha_CG_MeV")):
                    e = by[(round(h, 8), channel)]
                    er = rel[(round(h, 8), channel)]
                    max_e = max(max_e, abs(e - float(row[ecol])))
                    max_rel = max(max_rel, abs(er - float(row[rcol])))
            print(f"primary 32-trap: max |dE5|={max_e:.3e} MeV, "
                  f"max |d(E5-E4)|={max_rel:.3e} MeV")
            if max_e > args.max_primary_mev or max_rel > args.max_primary_mev:
                failures.append("primary n-alpha table exceeds tolerance")
        except (BenchmarkFailure, KeyError, ValueError) as exc:
            failures.append(f"primary table: {exc}")
            print(f"primary table: FAIL ({exc})")

        # Appendix D radial levels on the separate appendix-D trap grid.
        try:
            radial_text = " ".join(f"{value:.9f}" for value in radial_traps)
            radial_rows = run_job(
                args.binary, work, "radial", "n-alpha", fixtures["large"],
                work / "radial.csv", omega0=radial_text, levels=3)
            rby = {(round(float(r["h0_mev"]), 8), r["channel"],
                    int(r["index"])): float(r["relative_energy_mev"])
                   for r in radial_rows}
            max_r = 0.0
            for row in read_doc_csv_block(DOC, "n_alpha_trap_phase_points.csv"):
                key = (round(float(row["hbar_omega0_MeV"]), 8),
                       row["partial_wave"], int(row["radial_branch"]))
                max_r = max(max_r, abs(rby[key] - float(row["E_cm_MeV"])))
            print(f"appendix D 192 rows: max |dE_rel|={max_r:.3e} MeV")
            if max_r > args.max_radial_mev:
                failures.append("appendix D radial table exceeds tolerance")
        except (BenchmarkFailure, KeyError, ValueError) as exc:
            failures.append(f"radial table: {exc}")
            print(f"radial table: FAIL ({exc})")

        # Appendix F nested small/medium bases.
        try:
            nested = {"large": {(
                round(float(r["h0_mev"]), 8), r["channel"]):
                float(r["energy_mev"]) for r in large_rows}}
            for tag in ("small", "medium"):
                rows = run_job(args.binary, work, tag, "n-alpha",
                               fixtures[tag], work / f"{tag}.csv")
                nested[tag] = {(round(float(r["h0_mev"]), 8), r["channel"]):
                               float(r["energy_mev"]) for r in rows}
            max_n = 0.0
            for row in read_doc_csv_block(DOC,
                                          "separable_basis_convergence.csv"):
                h = float(row["hbar_omega0_MeV"])
                if h <= 0:
                    continue
                for channel in ("S", "P"):
                    for tag in ("small", "medium", "large"):
                        key = (round(h, 8), channel)
                        max_n = max(max_n, abs(nested[tag][key] -
                                               float(row[f"{channel}_{tag}_MeV"])))
            print(f"appendix F nested bases: max |dE|={max_n:.3e} MeV")
            if max_n > args.max_nested_mev:
                failures.append("appendix F nested table exceeds tolerance")
        except (BenchmarkFailure, KeyError, ValueError) as exc:
            failures.append(f"nested table: {exc}")
            print(f"nested table: FAIL ({exc})")

    if failures:
        for item in failures:
            print(f"benchmark: FAIL: {item}")
        return 1
    print("benchmark: n-alpha HO OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
