#!/usr/bin/env python3
"""Check the trapped unitary tetraneutron benchmark (R249 points)."""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

from common import (ROOT, BenchmarkFailure, read_csv_rows, run_checked,
                    write_fixture_variant)

# (label, x, shapes, width_scale, reference_E4, native_pin_E4, max_ref_delta_MeV)
CASES = (
    ("x=1.00", 1.00, 640, 16.0, 974.570255041, 974.570222797, 0.0002),
    ("x=0.98", 0.98, 640, 16 * 0.98, 953.016576856, 953.016545093, 0.0002),
    ("x=0.95", 0.95, 640, 16 * 0.95, 920.730320233, 920.730290685, 0.0002),
    ("x=0.90", 0.90, 640, 16 * 0.90, 867.049165440, 867.049140918, 0.0002),
    ("x=0.80", 0.80, 640, 16 * 0.80, 760.259803683, 760.259781371, 0.0002),
    ("x=0.75", 0.75, 640, 16 * 0.75, 707.210027779, 707.210005907, 0.0002),
    ("x=0.60", 0.60, 640, 16 * 0.60, 549.907655812, 549.907635076, 0.0002),
    ("x=0.50", 0.50, 640, 16 * 0.50, 447.128954381, 447.128938599, 0.0002),
    ("x=0.25", 0.25, 640, 16 * 0.25, 203.023467460, 203.023432486, 0.0002),
    ("x=0.10", 0.10, 1280, 16 * 0.10, 72.836498359, 72.836581256, 0.0002),
    ("x=0.02", 0.02, 1920, 1.0, 12.970847918, 12.976728770, 0.008),
    ("x=0.01", 0.01, 1280, 1.0, 6.294923335, 6.302027448, 0.009),
    ("x=0.005", 0.005, 1280, 1.0, 3.079189608, 3.089437055, 0.012),
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path,
                        default=ROOT / "build" / "gausscode-expert")
    parser.add_argument("--native-tolerance-mev", type=float, default=0.0002)
    args = parser.parse_args()
    if not args.binary.is_file():
        print(f"benchmark: FAIL: missing binary {args.binary}")
        return 1

    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="gausscode_bench_4n_") as tmp:
        work = Path(tmp)
        base = work / "alpha_1920.txt"
        try:
            run_checked([
                args.binary, "basis", "alpha",
                "--kind", "spin-local", "--family", "trial",
                "--shapes", "1920", "--seed", "817",
                "--range", "2.0", "--strength", "0", "--spin-strength", "0",
                "--traps", "0", "--out", base,
            ])
        except BenchmarkFailure as exc:
            print(f"benchmark: FAIL: basis generation: {exc}")
            return 1
        for label, x, shapes, scale, reference, native_ref, max_ref in CASES:
            fixture = work / f"alpha_{label}.txt"
            csv_path = work / f"x_{label}.csv"
            write_fixture_variant(
                base, fixture, width_scale=scale, shape_count=shapes,
                replace_header={
                    "physconst": ("physconst hbarC=197.3269804 "
                                  "mN=938.91799983344 mpi=138.03 gA=1.29 "
                                  "fpi=92.4 massP=938.27208943 "
                                  "r_proton=0.84075 r2_neutron=-0.1155"),
                    "overlap_tolerance": "overlap_tolerance 1e-12",
                },
            )
            hw = 165.8842932 * x
            try:
                run_checked([
                    args.binary, "perturb",
                    "--basis", fixture,
                    "--pair-h0", "-41.4710733,1.0,0.0,1.0",
                    "--sector", "0,0,0,4,1",
                    "--two-mt", "-4",
                    "--omega0", f"{hw:.9f}",
                    "--stop-at", "H0",
                    "--overlap-tolerance", "1e-12",
                    "--csv", csv_path,
                ])
                energy = float(read_csv_rows(csv_path)[0]["e0_mev"])
            except (BenchmarkFailure, OSError, ValueError, KeyError) as exc:
                failures.append(f"{label}: {exc}")
                print(f"{label}: FAIL ({exc})")
                continue
            delta = energy - reference
            print(f"{label} shapes={shapes}: E4int={energy:.9f} MeV "
                  f"ref={reference:.9f} delta={delta * 1000:+.3f} keV")
            if abs(delta) > max_ref:
                failures.append(
                    f"{label}: reference delta {delta * 1000:+.3f} keV "
                    f"exceeds {max_ref * 1000:.1f} keV")
            if abs(energy - native_ref) > args.native_tolerance_mev:
                failures.append(
                    f"{label}: native value moved from {native_ref:.9f} "
                    f"to {energy:.9f} MeV")

    if failures:
        for item in failures:
            print(f"benchmark: FAIL: {item}")
        return 1
    print("benchmark: tetraneutron OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
