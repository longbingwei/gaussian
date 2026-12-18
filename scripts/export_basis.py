#!/usr/bin/env python3
"""Write replay fixtures for the native dense solver (P1a/P1b, R10, O16).

Run from the repository root with the package importable:

  python scripts/export_basis.py --out cpp/tests/fixtures    # small cases
  python scripts/export_basis.py --large --out build/fixtures # + default set
  python scripts/export_basis.py --heavy --out build/fixtures/heavy # scans

The small hand-checkable cases are committed. --large adds the deuteron
cases (default forces, trap scan, spin-local 3S1/1S0, calibrated local
forces and seeded edge cases), triton/alpha SU(4) defaults, free trapped
triton/alpha, the spin-local triton/alpha (X/R widths of trial_shapes)
and their free cases, the reduced n-alpha configuration, the default A=6
basis and the free A=6 oscillator case. --heavy writes the A=6
902/1102-shape scans and the default n-alpha basis. The text format
(schema v3) is documented in cpp/include/gausscode/Fixture.h: header keys
and shortest-round-trip floats; the expected rows come from the Python
reference path (solve_nucleus, solve_nalpha, solve_a6).
"""
import argparse
from dataclasses import replace
import hashlib
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fewbody_cg import Interaction, solve_a6, solve_nalpha, solve_nucleus  # noqa: E402
from fewbody_cg.basis import (  # noqa: E402
    a6_basis, cluster_basis, cluster_pair_sources, compact_basis)
from fewbody_cg.model import geometry  # noqa: E402
from fewbody_cg.physconst import DEFAULT_PHYS_CONST  # noqa: E402
from fewbody_cg.solver import (  # noqa: E402
    OVERLAP_TOLERANCE, cluster_core, level_grid, spatial_matrices, spatial_operators)
from fewbody_cg.spin_local import trial_shapes  # noqa: E402
from fewbody_cg.symmetry import spatial_permutations  # noqa: E402

DEFORMED_GRID = (.1, .35, .9, 1.8, 3.5, 7., 14., 26., 48.)


def fmt(value):
    return repr(float(value))


def fmt_optional(value):
    return "nan" if value is None else repr(float(value))


def row_dict(level):
    return dict(h0=level.h0_mev, index=level.index, rank=level.rank,
                shapes=level.shapes, energy=level.energy_mev,
                matter=level.matter_radius_fm,
                ppr=level.point_proton_radius_fm,
                charge=level.charge_radius_fm,
                alpha=level.alpha_energy_mev,
                relative=level.relative_energy_mev,
                channel=level.channel)


def perm_weights(particles):
    _, weights = spatial_permutations(particles)
    return weights


def basis_hash(widths, directions):
    """SHA-256 of the widths then directions arrays as little-endian f8."""
    payload = (np.ascontiguousarray(widths, dtype="<f8").tobytes() +
               np.ascontiguousarray(directions, dtype="<f8").tobytes())
    return hashlib.sha256(payload).hexdigest()


def slot_samples(data, n):
    """Fixed raw kernel-slot samples (slots 0..3) for replay checks."""
    pairs = [(0, 0), (n - 1, n - 1)]
    if n > 1:
        pairs.append((0, n - 1))
    return [(slot, i, j, float(data[slot, i, j]))
            for slot in range(4) for i, j in pairs]


def core_indices(alpha_widths, core):
    """Indices of the alpha_subset-selected core widths."""
    indices = []
    for row in core:
        match = np.flatnonzero(np.all(alpha_widths == row[None], axis=(1, 2)))
        indices.append(int(match[0]))
    return indices


def write_fixture(path, *, system, particles, channel, force, kernel_force,
                  basis, traps, levels, overlap_tolerance, diagonal_floor, expected_rows,
                  perm_weights, alpha_basis=None, samples=None, comments=(),
                  physconst=DEFAULT_PHYS_CONST):
    widths, directions = basis
    widths = np.asarray(widths, dtype=float)
    directions = np.asarray(directions, dtype=float)
    n, d, _ = widths.shape
    lines = ["# fewbody-cg basis fixture v3"]
    for comment in comments:
        lines.append(f"# {comment}")
    lines.append(f"system {system}")
    lines.append(f"A {particles}")
    lines.append(f"channel {channel}")
    lines.append(f"force {force.kind} {fmt(force.range_fm)} "
                 f"{fmt(force.strength_mev)} {fmt(force.spin_mev)}")
    lines.append(f"kernel_force {kernel_force.kind} {fmt(kernel_force.range_fm)} "
                 f"{fmt(kernel_force.strength_mev)} {fmt(kernel_force.spin_mev)}")
    lines.append(physconst.fixture_line())
    lines.append(f"overlap_tolerance {fmt(overlap_tolerance)}")
    lines.append(f"diagonal_floor {fmt(diagonal_floor)}")
    lines.append("traps " + " ".join(fmt(h) for h in traps))
    lines.append(f"levels {levels}")
    lines.append(f"shapes {n}")
    lines.append("perm_weights " + " ".join(fmt(w) for w in perm_weights))
    lines.append(f"basis_hash {basis_hash(widths, directions)}")
    lines.append(f"expected {len(expected_rows)}")
    for r in expected_rows:
        lines.append(" ".join([
            fmt(r["h0"]), str(r["index"]), str(r["rank"]), str(r["shapes"]),
            fmt(r["energy"]), fmt(r["matter"]),
            fmt_optional(r.get("ppr")), fmt_optional(r.get("charge")),
            fmt_optional(r.get("alpha")), fmt_optional(r.get("relative")),
            r.get("channel", channel)]))
    lines.append("widths")
    for m in range(n):
        lines.append(" ".join(fmt(v) for v in widths[m].ravel()))
    lines.append("directions")
    for m in range(n):
        lines.append(" ".join(fmt(v) for v in directions[m].ravel()))
    if samples is not None:
        lines.append(f"checks {len(samples)}")
        for slot, i, j, value in samples:
            lines.append(f"{slot} {i} {j} {fmt(value)}")
    if alpha_basis is not None:
        alpha_widths = np.asarray(alpha_basis[0], dtype=float)
        alpha_directions = np.asarray(alpha_basis[1], dtype=float)
        lines.append(f"alpha_shapes {len(alpha_widths)}")
        lines.append("alpha_widths")
        for m in range(len(alpha_widths)):
            lines.append(" ".join(fmt(v) for v in alpha_widths[m].ravel()))
        lines.append("alpha_directions")
        for m in range(len(alpha_directions)):
            lines.append(" ".join(fmt(v) for v in alpha_directions[m].ravel()))
    path.write_text("\n".join(lines) + "\n")


def expected_from_basis(basis, kernel_force, channel, traps, levels, overlap_tolerance,
                        particles=2):
    data = spatial_matrices(particles, basis, kernel_force)
    ops = spatial_operators(data, 0, kernel_force, overlap_tolerance)
    rows = level_grid(ops, "deuteron", channel, particles, traps, levels,
                      len(basis[0]))
    return [row_dict(r) for r in rows]


def small_cases(out):
    jacobi, _ = geometry(2)
    direction = jacobi[-1]
    widths = np.array([0.35, 0.6, 1.1, 0.2, 0.9]).reshape(-1, 1, 1)
    directions = np.repeat(direction[None], len(widths), axis=0)
    basis = (widths, directions)
    weights = perm_weights(2)
    for name, kind, traps, levels in (
            ("deuteron_small_separable.txt", "separable", (0.0,), 1),
            ("deuteron_small_local_trap.txt", "local", (0.0, 0.5, 2.0), 2)):
        force = Interaction(kind)
        rows = expected_from_basis(basis, force, "0", traps, levels, OVERLAP_TOLERANCE)
        data = spatial_matrices(2, basis, force)
        write_fixture(out / name, system="deuteron", particles=2, channel="0",
                      force=force, kernel_force=force, basis=basis, traps=traps,
                      levels=levels, overlap_tolerance=OVERLAP_TOLERANCE, diagonal_floor=0.0,
                      expected_rows=rows, perm_weights=weights,
                      samples=slot_samples(data, len(widths)))
        print(f"wrote {out / name} ({len(rows)} rows)")


def deuteron_cases(out):
    jacobi, _ = geometry(2)
    direction = jacobi[-1]
    weights = perm_weights(2)

    def emit(name, force, kernel_force, channel, basis, traps, levels, rows):
        data = spatial_matrices(2, basis, kernel_force)
        write_fixture(out / name, system="deuteron", particles=2,
                      channel=channel, force=force, kernel_force=kernel_force,
                      basis=basis, traps=traps, levels=levels, overlap_tolerance=OVERLAP_TOLERANCE,
                      diagonal_floor=0.0, expected_rows=rows,
                      perm_weights=weights,
                      samples=slot_samples(data, len(basis[0])))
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

    for name, range_fm, strength in (
            ("deuteron_calibrated_1.txt", 2.06472, -42.28376),
            ("deuteron_calibrated_2.txt", 1.6537, -60.35)):
        force = Interaction("local", range_fm, strength)
        basis = compact_basis(2, shapes, seed, force)
        rows = expected_from_basis(basis, force, "0", (0.0,), 1, OVERLAP_TOLERANCE)
        emit(name, force, force, "0", basis, (0.0,), 1, rows)

    # Seeded edge cases: rank-deficient 40-width basis (rank 17, a kept
    # overlap direction at 4e-11 of the largest and positive levels that
    # move by 2e-6 MeV between LAPACK builds), duplicate widths, single
    # shape, a free trap and near-dependent widths.
    rng = np.random.default_rng(2026)
    for count in (1, 2, 3, 7, 40):
        rng.uniform(-3.0, 2.0, count)
        random40 = np.exp(rng.uniform(-3.0, 2.0, count))
    free = np.exp(rng.uniform(-2.0, 1.0, 6))

    def basis_of(widths):
        values = np.asarray(widths, dtype=float)
        return (values.reshape(-1, 1, 1),
                np.repeat(direction[None], len(values), axis=0))

    for name, widths, force, traps, levels in (
            ("deuteron_edge_rank_deficient.txt", random40, Interaction("local"),
             (0.0,), 3),
            ("deuteron_edge_duplicates.txt", [0.5, 0.5, 0.5, 1.3, 1.3],
             Interaction("local"), (0.0, 1.0), 2),
            ("deuteron_edge_single.txt", [np.exp(0.5)], Interaction("local"),
             (0.0, 12.0), 1),
            ("deuteron_edge_free_trap.txt", free,
             Interaction("separable", strength_mev=0.0), (12.0,), 2),
            ("deuteron_edge_neardependent.txt",
             [0.4, 0.4 * (1 + 1e-13), 0.9, 2.0], Interaction("local"),
             (0.0,), 2)):
        basis = basis_of(widths)
        rows = expected_from_basis(basis, force, "0", traps, levels, OVERLAP_TOLERANCE)
        emit(name, force, force, "0", basis, traps, levels, rows)


def nucleus_cases(out):
    for name, particles, kind in (
            ("triton_separable.txt", 3, "separable"),
            ("alpha_separable.txt", 4, "separable"),
            ("triton_local.txt", 3, "local"),
            ("alpha_local.txt", 4, "local")):
        force = Interaction(kind)
        shapes = 320 if particles == 3 else 620
        seed = 513 if particles == 3 else 817
        system = "triton" if particles == 3 else "alpha"
        basis = compact_basis(particles, shapes, seed, force)
        rows = [row_dict(r) for r in solve_nucleus(particles, force=force)]
        data = spatial_matrices(particles, basis, force)
        write_fixture(out / name, system=system, particles=particles,
                      channel="0", force=force, kernel_force=force, basis=basis,
                      traps=(0.0,), levels=1, overlap_tolerance=OVERLAP_TOLERANCE,
                      diagonal_floor=0.0, expected_rows=rows,
                      perm_weights=perm_weights(particles),
                      samples=slot_samples(data, shapes))
        print(f"wrote {out / name} ({len(rows)} rows)")
    # Noninteracting trapped triton and alpha (test_free_trap_gaussian).
    for name, particles in (("triton_free.txt", 3), ("alpha_free.txt", 4)):
        force = Interaction("separable", strength_mev=0.0)
        shapes = 100
        seed = 513 if particles == 3 else 817
        system = "triton" if particles == 3 else "alpha"
        basis = compact_basis(particles, shapes, seed, force)
        rows = [row_dict(r) for r in solve_nucleus(particles, (12.0,), force,
                                                   shapes=shapes)]
        data = spatial_matrices(particles, basis, force)
        write_fixture(out / name, system=system, particles=particles,
                      channel="0", force=force, kernel_force=force, basis=basis,
                      traps=(12.0,), levels=1, overlap_tolerance=OVERLAP_TOLERANCE,
                      diagonal_floor=0.0, expected_rows=rows,
                      perm_weights=perm_weights(particles),
                      samples=slot_samples(data, shapes))
        print(f"wrote {out / name} ({len(rows)} rows)")


def spin_cases(out):
    """Spin-local A=3,4 fixtures: widths are the X/R trial shapes of
    spin_local.trial_shapes (replayed; the Sobol stream stays Python)."""
    def emit(name, particles, force, shapes, traps):
        widths = trial_shapes(particles, force, shapes, 38603)
        rows = [row_dict(r) for r in solve_nucleus(
            particles, traps, force, shapes=shapes)]
        basis = (widths, np.zeros((shapes, particles - 1)))
        system = "triton" if particles == 3 else "alpha"
        write_fixture(out / name, system=system, particles=particles,
                      channel="0", force=force, kernel_force=force, basis=basis,
                      traps=traps, levels=1, overlap_tolerance=OVERLAP_TOLERANCE,
                      diagonal_floor=2e-8, expected_rows=rows,
                      perm_weights=perm_weights(particles))
        print(f"wrote {out / name} ({len(rows)} rows)")

    force = Interaction("spin-local")
    emit("triton_spin_local.txt", 3, force, 320, (0.0,))
    emit("alpha_spin_local.txt", 4, force, 420, (0.0,))
    free = Interaction("spin-local", strength_mev=0.0, spin_mev=0.0)
    emit("triton_spin_free.txt", 3, free, 100, (12.0,))
    emit("alpha_spin_free.txt", 4, free, 100, (12.0,))


def nalpha_cases(out, name, traps, alpha_shapes, core_shapes, compact_shapes,
                 relative_widths):
    force = Interaction("separable")
    seed = 991
    core, _ = cluster_core(traps, force, alpha_shapes, core_shapes, OVERLAP_TOLERANCE)
    relative = cluster_basis(core, np.geomspace(
        min(.005, min(traps) / 5), max(60., 2 * max(traps)), relative_widths))
    deformed = cluster_pair_sources(core[:8], DEFORMED_GRID, force)
    compact = compact_basis(5, compact_shapes, seed, force)
    basis = tuple(np.concatenate(part) for part in zip(relative, deformed, compact))
    rows = [row_dict(r) for r in solve_nalpha(
        traps, force, "both", 1, OVERLAP_TOLERANCE, alpha_shapes, core_shapes,
        compact_shapes, relative_widths, seed)]
    alpha = compact_basis(4, alpha_shapes, 817, force)
    indices = core_indices(alpha[0], core)
    write_fixture(out / name, system="n-alpha", particles=5, channel="both",
                  force=force, kernel_force=force, basis=basis, traps=traps,
                  levels=1, overlap_tolerance=OVERLAP_TOLERANCE, diagonal_floor=0.0,
                  expected_rows=rows, perm_weights=perm_weights(5),
                  alpha_basis=alpha,
                  comments=[f"core_indices {' '.join(map(str, indices))}"])
    print(f"wrote {out / name} ({len(rows)} rows)")


def a6_cases(out, name, force, traps, levels, alpha_shapes, core_shapes,
             compact_shapes, relative_widths):
    seed = 1669
    core, _ = cluster_core(traps, force, alpha_shapes, core_shapes, OVERLAP_TOLERANCE,
                           include_trap_widths=True)
    basis = a6_basis(core, traps, relative_widths, compact_shapes, seed, force)
    rows = [row_dict(r) for r in solve_a6(
        traps, force, levels, OVERLAP_TOLERANCE, alpha_shapes, core_shapes,
        compact_shapes, relative_widths, seed)]
    alpha = compact_basis(4, alpha_shapes, 817, force)
    indices = core_indices(alpha[0], core)
    write_fixture(out / name, system="a6", particles=6, channel="0+ [42]",
                  force=force, kernel_force=force, basis=basis, traps=traps,
                  levels=levels, overlap_tolerance=OVERLAP_TOLERANCE, diagonal_floor=0.0,
                  expected_rows=rows, perm_weights=perm_weights(6),
                  alpha_basis=alpha,
                  comments=[f"core_indices {' '.join(map(str, indices))}"])
    print(f"wrote {out / name} ({len(rows)} rows)")


def large_cases(out):
    deuteron_cases(out)
    nucleus_cases(out)
    spin_cases(out)
    nalpha_cases(out, "nalpha_reduced.txt", (0.25, 0.5), 250, 16, 250, 22)
    a6_scan = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0)
    a6_cases(out, "a6_default.txt", Interaction("separable"), a6_scan, 2, 620,
             8, 200, 5)
    a6_cases(out, "a6_free.txt", Interaction("separable", strength_mev=0.0),
             (2.0,), 1, 40, 2, 0, 3)


def heavy_cases(out):
    a6_scan = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0)
    a6_cases(out, "a6_902.txt", Interaction("separable"), a6_scan, 2, 620, 10,
             400, 7)
    a6_cases(out, "a6_1102.txt", Interaction("separable"), a6_scan, 2, 620, 10,
             600, 7)
    nalpha_cases(out, "nalpha_default.txt", (0.25, 0.35, 0.5, 1.0), 620, 28,
                 800, 26)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--large", action="store_true",
                      help="write the small and default fixture sets")
    mode.add_argument("--heavy", action="store_true",
                      help="write the heavy scan fixtures (A=6 902/1102, default n-alpha)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.heavy:
        heavy_cases(args.out)
        return 0
    small_cases(args.out)
    if args.large:
        large_cases(args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
