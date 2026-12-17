#!/usr/bin/env python3
"""Write replay fixtures for the native dense solver (P1a, R10; P1b is O16).

Run from the repository root with the package importable:

  python scripts/export_basis.py --out cpp/tests/fixtures           # small cases
  python scripts/export_basis.py --out build/fixtures --large       # + generated cases

The small hand-checkable cases are committed; --large adds the default
160-shape deuteron cases (separable, local, trap scan, spin-local 3S1 and
1S0), the two calibrated local forces of examples/deuteron.csv and seeded
edge cases (rank-deficient, duplicates, single shape, free trap,
near-dependent widths). The text format (schema v1) is documented in
cpp/include/gausscode/Fixture.h: header keys and 17-significant-digit
floats; the expected rows come from the Python reference path
(spatial_matrices -> spatial_operators -> level_grid).
"""
import argparse
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fewbody_cg import Interaction, solve_nucleus  # noqa: E402
from fewbody_cg.basis import compact_basis  # noqa: E402
from fewbody_cg.model import geometry  # noqa: E402
from fewbody_cg.solver import (  # noqa: E402
    CUTOFF, level_grid, spatial_matrices, spatial_operators)
from fewbody_cg.symmetry import spatial_permutations  # noqa: E402


def fmt(value):
    return repr(float(value))


def write_fixture(path, *, particles, channel, force, kernel_force, basis,
                  traps, levels, cutoff, diagonal_floor, expected_rows,
                  perm_weights):
    widths, directions = basis
    widths = np.asarray(widths, dtype=float)
    directions = np.asarray(directions, dtype=float)
    n, d, _ = widths.shape
    lines = ["# fewbody-cg basis fixture v1"]
    lines.append(f"A {particles}")
    lines.append(f"channel {channel}")
    lines.append(f"force {force.kind} {fmt(force.range_fm)} "
                 f"{fmt(force.strength_mev)} {fmt(force.spin_mev)}")
    lines.append(f"kernel_force {kernel_force.kind} {fmt(kernel_force.range_fm)} "
                 f"{fmt(kernel_force.strength_mev)} {fmt(kernel_force.spin_mev)}")
    lines.append(f"cutoff {fmt(cutoff)}")
    lines.append(f"diagonal_floor {fmt(diagonal_floor)}")
    lines.append("traps " + " ".join(fmt(h) for h in traps))
    lines.append(f"levels {levels}")
    lines.append(f"shapes {n}")
    lines.append("perm_weights " + " ".join(fmt(w) for w in perm_weights))
    lines.append(f"expected {len(expected_rows)}")
    for r in expected_rows:
        lines.append(" ".join([
            fmt(r["h0"]), str(r["index"]), str(r["rank"]), str(r["shapes"]),
            fmt(r["energy"]), fmt(r["matter"]), fmt(r["ppr"]), fmt(r["charge"])]))
    lines.append("widths")
    for m in range(n):
        lines.append(" ".join(fmt(v) for v in widths[m].ravel()))
    lines.append("directions")
    for m in range(n):
        lines.append(" ".join(fmt(v) for v in directions[m].ravel()))
    path.write_text("\n".join(lines) + "\n")


def expected_from_basis(basis, kernel_force, channel, traps, levels, cutoff,
                        particles=2):
    data = spatial_matrices(particles, basis, kernel_force)
    ops = spatial_operators(data, 0, kernel_force, cutoff)
    rows = level_grid(ops, "deuteron", channel, particles, traps, levels,
                      len(basis[0]))
    return [dict(h0=r.h0_mev, index=r.index, rank=r.rank, shapes=r.shapes,
                 energy=r.energy_mev, matter=r.matter_radius_fm,
                 ppr=r.point_proton_radius_fm, charge=r.charge_radius_fm)
            for r in rows]


def row_dict(level):
    return dict(h0=level.h0_mev, index=level.index, rank=level.rank,
                shapes=level.shapes, energy=level.energy_mev,
                matter=level.matter_radius_fm,
                ppr=level.point_proton_radius_fm,
                charge=level.charge_radius_fm)


def small_cases(out):
    jacobi, _ = geometry(2)
    direction = jacobi[-1]
    widths = np.array([0.35, 0.6, 1.1, 0.2, 0.9]).reshape(-1, 1, 1)
    directions = np.repeat(direction[None], len(widths), axis=0)
    basis = (widths, directions)
    _, weights = spatial_permutations(2)
    for name, kind, traps, levels in (
            ("deuteron_small_separable.txt", "separable", (0.0,), 1),
            ("deuteron_small_local_trap.txt", "local", (0.0, 0.5, 2.0), 2)):
        force = Interaction(kind)
        rows = expected_from_basis(basis, force, "0", traps, levels, CUTOFF)
        write_fixture(out / name, particles=2, channel="0", force=force,
                      kernel_force=force, basis=basis, traps=traps,
                      levels=levels, cutoff=CUTOFF, diagonal_floor=0.0,
                      expected_rows=rows, perm_weights=weights)
        print(f"wrote {out / name} ({len(rows)} rows)")


def large_cases(out):
    _, weights = spatial_permutations(2)

    def emit(name, force, kernel_force, channel, basis, traps, levels, rows):
        write_fixture(out / name, particles=2, channel=channel, force=force,
                      kernel_force=kernel_force, basis=basis, traps=traps,
                      levels=levels, cutoff=CUTOFF, diagonal_floor=0.0,
                      expected_rows=rows, perm_weights=weights)
        print(f"wrote {out / name} ({len(rows)} rows)")

    shapes, seed = 160, 233
    for kind in ("separable", "local"):
        force = Interaction(kind)
        basis = compact_basis(2, shapes, seed, force)
        rows = [row_dict(r) for r in solve_nucleus(2, force=force)]
        emit(f"deuteron_{kind}.txt", force, force, "0", basis, (0.0,), 1, rows)

    traps = (0.0, 0.5, 2.0)
    force = Interaction("local")
    basis = compact_basis(2, shapes, seed, force)
    rows = [row_dict(r) for r in solve_nucleus(2, traps=traps, force=force,
                                               levels=2)]
    emit("deuteron_local_trap.txt", force, force, "0", basis, traps, 2, rows)

    force = Interaction("spin-local")
    channels = solve_nucleus(2, force=force)
    for name, channel, strength, row in (
            ("deuteron_spin_3S1.txt", "3S1", force.strength_mev + force.spin_mev,
             channels[0]),
            ("deuteron_spin_1S0.txt", "1S0",
             force.strength_mev - 3 * force.spin_mev, channels[1])):
        kernel_force = replace(force, kind="local", strength_mev=strength,
                               spin_mev=0.0)
        basis = compact_basis(2, shapes, seed, kernel_force)
        emit(name, force, kernel_force, channel, basis, (0.0,), 1, [row_dict(row)])


def calibrated_cases(out):
    _, weights = spatial_permutations(2)
    for name, range_fm, strength in (
            ("deuteron_calibrated_1.txt", 2.06472, -42.28376),
            ("deuteron_calibrated_2.txt", 1.6537, -60.35)):
        force = Interaction("local", range_fm, strength)
        basis = compact_basis(2, 160, 233, force)
        rows = expected_from_basis(basis, force, "0", (0.0,), 1, CUTOFF)
        write_fixture(out / name, particles=2, channel="0", force=force,
                      kernel_force=force, basis=basis, traps=(0.0,), levels=1,
                      cutoff=CUTOFF, diagonal_floor=0.0, expected_rows=rows,
                      perm_weights=weights)
        print(f"wrote {out / name} ({len(rows)} rows)")


def edge_cases(out):
    _, weights = spatial_permutations(2)
    jacobi, _ = geometry(2)
    direction = jacobi[-1]
    # Widths of the audited rank-deficient case (rank 17 of 40, a kept
    # overlap direction at 4e-11 of the largest and positive-energy levels
    # that move by 2e-6 MeV between LAPACK builds): the stream after the
    # 1, 2, 3 and 7 width draws of the same generator.
    rng = np.random.default_rng(2026)
    for count in (1, 2, 3, 7, 40):
        rng.uniform(-3.0, 2.0, count)
        random40 = np.exp(rng.uniform(-3.0, 2.0, count))
    free = np.exp(rng.uniform(-2.0, 1.0, 6))

    def basis_of(widths):
        values = np.asarray(widths, dtype=float)
        return (values.reshape(-1, 1, 1),
                np.repeat(direction[None], len(values), axis=0))

    cases = (
        ("deuteron_edge_rank_deficient.txt", random40, Interaction("local"),
         (0.0,), 3),
        ("deuteron_edge_duplicates.txt", [0.5, 0.5, 0.5, 1.3, 1.3],
         Interaction("local"), (0.0, 1.0), 2),
        ("deuteron_edge_single.txt", [np.exp(0.5)], Interaction("local"),
         (0.0, 12.0), 1),
        ("deuteron_edge_free_trap.txt", free,
         Interaction("separable", strength_mev=0.0), (12.0,), 2),
        ("deuteron_edge_neardependent.txt", [0.4, 0.4 * (1 + 1e-13), 0.9, 2.0],
         Interaction("local"), (0.0,), 2),
    )
    for name, widths, force, traps, levels in cases:
        basis = basis_of(widths)
        rows = expected_from_basis(basis, force, "0", traps, levels, CUTOFF)
        write_fixture(out / name, particles=2, channel="0", force=force,
                      kernel_force=force, basis=basis, traps=traps,
                      levels=levels, cutoff=CUTOFF, diagonal_floor=0.0,
                      expected_rows=rows, perm_weights=weights)
        print(f"wrote {out / name} ({len(rows)} rows)")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--large", action="store_true",
                        help="also write the default 160-shape deuteron cases")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    small_cases(args.out)
    if args.large:
        large_cases(args.out)
        calibrated_cases(args.out)
        edge_cases(args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
