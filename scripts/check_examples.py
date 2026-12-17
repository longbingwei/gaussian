#!/usr/bin/env python3
"""Regenerate examples/*.csv with the CLI and compare with the committed rows.

Standalone implementation of the reference-data protocol in docs/testing.md
(open item O01, plan P0):

  python scripts/check_examples.py            # check
  python scripts/check_examples.py --update   # re-baseline (review git diff)

Each of the fourteen CLI runs writes its own CSV in a temporary directory;
the data rows are concatenated in the documented order under the first
header and compared with examples/<file>.  Acceptance: identical text
columns, identical rank and counts except the documented spin-local triton
cutoff crossing, |dE| <= 1e-6 MeV, |dr| <= 1e-6 fm.
"""

import argparse
import csv
import math
import os
import platform
import subprocess
import sys
import tempfile
import time
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"

A6 = ("a6", "--omega0", "0.25", "0.5", "1", "2", "4", "8", "--levels", "2")

RUNS = {
    "deuteron.csv": [
        ["deuteron"],
        ["deuteron", "--force", "local"],
        ["deuteron", "--force", "spin-local"],
        ["deuteron", "--force", "local", "--range", "2.06472", "--strength", "-42.28376"],
        ["deuteron", "--force", "local", "--range", "1.6537", "--strength", "-60.35"],
    ],
    "charge_radii.csv": [
        ["triton"],
        ["alpha"],
        ["triton", "--force", "local"],
        ["alpha", "--force", "local"],
        ["triton", "--force", "spin-local"],
        ["alpha", "--force", "spin-local"],
    ],
    "a6_convergence.csv": [
        list(A6),
        list(A6) + ["--core-shapes", "10", "--relative-widths", "7", "--compact-shapes", "400"],
        list(A6) + ["--core-shapes", "10", "--relative-widths", "7", "--compact-shapes", "600"],
    ],
}
ROWS = {"deuteron.csv": 6, "charge_radii.csv": 6, "a6_convergence.csv": 36}
TEXT = {"system", "channel", "force"}
INTEGER = {"index", "shapes", "rank"}
TOLERANCE = 1e-6
# Documented overlap-cutoff crossing (docs/testing.md): the triton spin-local
# rank is 368 on this platform and 370 in the committed row.
RANK_EXCEPTIONS = {("triton", "spin-local")}


def environment():
    def version(name):
        try:
            return metadata.version(name)
        except metadata.PackageNotFoundError:
            return "absent"

    return {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python": platform.python_version(),
        "numpy": version("numpy"),
        "scipy": version("scipy"),
        "threadpoolctl": version("threadpoolctl"),
        "CXX": os.environ.get("CXX", "(default)"),
        "FEWBODY_CG_OPENMP": os.environ.get("FEWBODY_CG_OPENMP", "(default)"),
    }


def generate(target, workdir):
    """Run the CLI commands for one reference file; return parsed rows."""
    stem = Path(target).stem
    header = None
    rows = []
    for index, command in enumerate(RUNS[target], 1):
        out = workdir / f"{stem}_{index}.csv"
        process = subprocess.run(
            [sys.executable, "-m", "fewbody_cg", *command, "--csv", str(out)],
            cwd=ROOT, capture_output=True, text=True)
        if process.returncode != 0:
            raise RuntimeError(
                f"{target}: run {index} failed\n  {' '.join(command)}\n{process.stderr.strip()}")
        with out.open(newline="") as stream:
            reader = csv.reader(stream)
            lines = list(reader)
        if not lines:
            raise RuntimeError(f"{target}: run {index} wrote no rows")
        if header is None:
            header = lines[0]
        elif lines[0] != header:
            raise RuntimeError(f"{target}: run {index} header differs")
        rows.extend(lines[1:])
    if len(rows) != ROWS[target]:
        raise RuntimeError(f"{target}: expected {ROWS[target]} rows, got {len(rows)}")
    return header, rows


def write_csv(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def compare(target, header, rows, committed):
    """Compare regenerated rows with one committed file; return (failures, diffs)."""
    failures = []
    diffs = {}
    if committed is None:
        return [f"{target}: committed file missing"], diffs
    with committed.open(newline="") as stream:
        reference = list(csv.reader(stream))
    if not reference:
        return [f"{target}: committed file empty"], diffs
    if reference[0] != header:
        failures.append(f"{target}: header differs from committed")
        return failures, diffs
    if len(reference) - 1 != len(rows):
        failures.append(f"{target}: row count {len(rows)} vs {len(reference) - 1}")
        return failures, diffs
    columns = header
    force_index = columns.index("force") if "force" in columns else -1
    for number, (got, want) in enumerate(zip(rows, reference[1:], strict=True), 1):
        if len(got) != len(columns):
            failures.append(f"{target}: row {number} has {len(got)} fields")
            continue
        label = f"{target}: row {number} ({want[0]}/{want[1]})"
        for name, a, b in zip(columns, got, want, strict=True):
            if name in TEXT:
                if a != b:
                    failures.append(f"{label}: {name} {a!r} vs {b!r}")
                continue
            if name in INTEGER:
                if a != b:
                    key = (want[0], want[force_index]) if force_index >= 0 else None
                    if name == "rank" and key in RANK_EXCEPTIONS:
                        print(f"  note: {label}: documented cutoff crossing rank {a} vs {b}")
                    else:
                        failures.append(f"{label}: {name} {a} vs {b}")
                continue
            if (a == "") != (b == ""):
                failures.append(f"{label}: {name} blank mismatch {a!r} vs {b!r}")
                continue
            if a == "":
                continue
            try:
                x, y = float(a), float(b)
            except ValueError:
                failures.append(f"{label}: {name} not numeric ({a!r}, {b!r})")
                continue
            if not (math.isfinite(x) and math.isfinite(y)):
                failures.append(f"{label}: {name} non-finite")
                continue
            delta = abs(x - y)
            diffs[name] = max(diffs.get(name, 0.0), delta)
            tolerance = TOLERANCE if name.endswith(("_mev", "_fm")) and name not in (
                "h0_mev", "range_fm") else 1e-9
            if delta > tolerance:
                failures.append(f"{label}: {name} differs by {delta:.3e}")
    energies = max((diffs.get(k, 0.0) for k in
                    ("energy_mev", "alpha_energy_mev", "relative_energy_mev")), default=0.0)
    radii = max((diffs.get(k, 0.0) for k in
                 ("matter_radius_fm", "point_proton_radius_fm", "charge_radius_fm")), default=0.0)
    print(f"  {target}: {len(rows)} rows, max |dE| {energies:.2e} MeV, max |dr| {radii:.2e} fm")
    return failures, diffs


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--update", action="store_true",
                        help="rewrite examples/*.csv instead of comparing")
    parser.add_argument("--keep", type=Path, help="write regenerated files into this directory")
    args = parser.parse_args()

    print("environment:", ", ".join(f"{k}={v}" for k, v in environment().items()))
    t0 = time.perf_counter()
    failures = []
    with tempfile.TemporaryDirectory(prefix="fewbody_check_") as directory:
        workdir = Path(directory)
        for target in RUNS:
            started = time.perf_counter()
            header, rows = generate(target, workdir)
            assembled = workdir / target
            write_csv(assembled, header, rows)
            elapsed = time.perf_counter() - started
            print(f"{target}: generated in {elapsed:.1f} s")
            if args.update:
                write_csv(EXAMPLES / target, header, rows)
                print(f"  updated examples/{target}")
                continue
            found, _ = compare(target, header, rows, EXAMPLES / target)
            failures.extend(found)
        if args.keep:
            args.keep.mkdir(parents=True, exist_ok=True)
            for target in RUNS:
                source = workdir / target
                if source.exists():
                    (args.keep / target).write_bytes(source.read_bytes())
            print(f"kept regenerated files in {args.keep}")
    print(f"total {time.perf_counter() - t0:.1f} s")
    if args.update:
        print("re-baselined; review git diff examples/ before committing")
        return 0
    if failures:
        print(f"FAILED ({len(failures)} issues)")
        for line in failures[:40]:
            print(" ", line)
        return 1
    print("OK: reference data within acceptance")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
