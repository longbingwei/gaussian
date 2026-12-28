#!/usr/bin/env python3
"""Check the finite-scattering-length SU(4) 2NF+3NF alpha benchmarks."""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

from common import (ROOT, BenchmarkFailure, read_csv_rows,
                    replace_fixture_physconst, run_checked)

CASES = (
    ("harder", 1.000000000000, -45.531487526673, 20.498901102842,
     -30.100820276, -30.100800265),
    ("zero-3NF-control", 1.345254199200, -26.039806287409, 0.0,
     -35.508110170, -35.508104240),
    ("range-matched", 1.504661831902, -21.156379237759, -3.616018958557,
     -37.417407784, -37.417399120),
)
MASS_N = 938.91799983344


def write_inventory(path: Path, name: str, radius: float,
                    pair_strength: float, three_nf_strength: float) -> None:
    kappa = 4.0 / (radius * radius)
    path.write_text("\n".join([
        "gausscode operator inventory v1",
        "force_set = 0",
        "profile = core",
        f"parameter_set = benchmark-su4-{name}",
        "h0_model = su4-common",
        "term label=nn-h0 kind=NNCommon placement=H0 "
        f"strength={pair_strength:.17g} range_fm={radius:.17g} "
        "regulator=none source=benchmark",
        "term label=3nf-h0 kind=Scalar3NF placement=H0 "
        f"kappa_fm2={kappa:.17g} strength={three_nf_strength:.17g} "
        "regulator=none source=benchmark",
        "term label=pair-w1 kind=SeparablePair placement=W1 "
        f"singlet_strength=0.0 triplet_strength=0.0 range_fm={radius:.17g} "
        "regulator=none source=benchmark",
        "term label=3nf-w1 kind=Scalar3NF placement=W1 "
        "kappa_fm2=1.0 strength=0.0 regulator=none source=benchmark",
        "term label=4nf-w1 kind=Model4NF placement=W1 "
        "kappa_fm2=1.0 strength=0.0 regulator=none source=benchmark",
    ]) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expert-binary", type=Path,
                        default=ROOT / "build" / "gausscode-expert")
    parser.add_argument("--core-binary", type=Path,
                        default=ROOT / "build" / "gausscode")
    parser.add_argument("--reference-tolerance-mev", type=float, default=0.03)
    parser.add_argument("--native-tolerance-mev", type=float, default=1e-4)
    args = parser.parse_args()
    for path in (args.expert_binary, args.core_binary):
        if not path.is_file():
            print(f"benchmark: FAIL: missing binary {path}")
            return 1

    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="gausscode_bench_su4_") as tmp:
        work = Path(tmp)
        for name, radius, pair_strength, three_nf_strength, ref, native_ref in CASES:
            fixture = work / f"{name}.fixture"
            inventory = work / f"{name}.inv"
            csv_path = work / f"{name}.csv"
            try:
                run_checked([
                    args.expert_binary, "basis", "alpha",
                    "--kind", "spin-local", "--family", "trial",
                    "--shapes", "320", "--seed", "817",
                    "--range", f"{radius:.17g}",
                    "--strength", "0", "--spin-strength", "0",
                    "--traps", "0", "--out", fixture,
                ])
                replace_fixture_physconst(fixture, MASS_N)
                write_inventory(inventory, name, radius, pair_strength,
                                three_nf_strength)
                run_checked([
                    args.core_binary, "run",
                    "--basis", fixture, "--inventory", inventory,
                    "--system", "alpha", "--force-set", "0",
                    "--sector", "L=0, S=0, J=0, T=0, parity=+",
                    "--two-mt", "0", "--omega0", "0", "--stop-at", "H0",
                    "--csv", csv_path,
                ])
                energy = float(read_csv_rows(csv_path)[0]["e0_mev"])
            except (BenchmarkFailure, OSError, ValueError, KeyError) as exc:
                failures.append(f"{name}: {exc}")
                print(f"{name}: FAIL ({exc})")
                continue
            print(f"{name}: E0={energy:.9f} MeV "
                  f"ref={ref:.9f} delta={(energy - ref) * 1000:+.3f} keV "
                  f"native-pin-delta={(energy - native_ref) * 1000:+.6f} keV")
            if abs(energy - ref) > args.reference_tolerance_mev:
                failures.append(
                    f"{name}: reference error {abs(energy - ref):.6f} MeV "
                    f"exceeds {args.reference_tolerance_mev} MeV")
            if abs(energy - native_ref) > args.native_tolerance_mev:
                failures.append(
                    f"{name}: native value moved from "
                    f"{native_ref:.9f} to {energy:.9f} MeV")

    if failures:
        for item in failures:
            print(f"benchmark: FAIL: {item}")
        return 1
    print("benchmark: SU(4) finite-a OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
