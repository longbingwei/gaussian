#!/usr/bin/env python3
"""Check the trapped unitary trineutron benchmark (R225/R246 points)."""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

from common import ROOT, BenchmarkFailure, read_csv_rows, run_checked

BASES = ROOT / "examples" / "force-sets" / "bases"
# (label, hbar*omega0, reference E3int, (320-shape pin, 640-shape pin))
CASES = (
    ("x=0.02", 3.317685864, 9.379206842, (9.396118354, 9.390001140)),
    ("x=0.01", 1.658842932, 4.659993088, (4.670005255, 4.669523554)),
)
FILES = ("triton_l1_320.txt", "triton_l1_640.txt")
PAIR_H0 = "-41.4710733,1.0,0.0,1.0"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path,
                        default=ROOT / "build" / "gausscode-expert")
    parser.add_argument("--max-error-mev", type=float, default=0.02)
    parser.add_argument("--native-tolerance-mev", type=float, default=0.0002)
    args = parser.parse_args()
    if not args.binary.is_file():
        print(f"benchmark: FAIL: missing binary {args.binary}")
        return 1

    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="gausscode_bench_3n_") as tmp:
        work = Path(tmp)
        for label, hw, reference, pins in CASES:
            errors: dict[str, float] = {}
            for name, native_pin in zip(FILES, pins):
                csv_path = work / f"{label}_{name}.csv"
                try:
                    run_checked([
                        args.binary, "solve",
                        "--basis", BASES / name,
                        "--pair-h0", PAIR_H0,
                        "--sector", "1,1,3,3,-1",
                        "--omega0", str(hw),
                        "--overlap-tolerance", "1e-8",
                        "--csv", csv_path,
                    ])
                    row = read_csv_rows(csv_path)[0]
                    energy = float(row["e0_mev"])
                except (BenchmarkFailure, OSError, ValueError, KeyError) as exc:
                    print(f"{label} {name}: FAIL ({exc})")
                    failures.append(f"{label} {name}: {exc}")
                    continue
                delta = energy - reference
                errors[name] = abs(delta)
                native_delta = energy - native_pin
                print(f"{label} {name}: E={energy:.9f} MeV, "
                      f"ref={reference:.9f}, delta={delta * 1000:+.3f} keV, "
                      f"native-pin-delta={native_delta * 1000:+.6f} keV")
                if abs(delta) > args.max_error_mev:
                    failures.append(
                        f"{label} {name}: |delta|={abs(delta):.6f} MeV "
                        f"exceeds {args.max_error_mev} MeV"
                    )
                if abs(native_delta) > args.native_tolerance_mev:
                    failures.append(
                        f"{label} {name}: native value moved from "
                        f"{native_pin:.9f} to {energy:.9f} MeV"
                    )
            if len(errors) == 2 and not (
                    errors[FILES[1]] <= errors[FILES[0]]):
                failures.append(
                    f"{label}: 640-shape error is larger than 320-shape error"
                )

    if failures:
        for item in failures:
            print(f"benchmark: FAIL: {item}")
        return 1
    print("benchmark: trineutron OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
