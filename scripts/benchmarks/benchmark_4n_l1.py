#!/usr/bin/env python3
"""Check the trapped 4N L=1 benchmark against the external source package."""

from __future__ import annotations

import argparse
import os
import sys
import tempfile
import zipfile
from pathlib import Path

from common import (ROOT, BenchmarkFailure, read_csv_rows,
                    read_doc_csv_block, run_checked, skip)

DOC = ROOT / "docs" / "4N_L1_HO_Benchmarks.txt"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=None,
                        help="4N_L1_HO_CG_code.zip companion source package")
    parser.add_argument("--tolerance-mev", type=float, default=1e-6)
    args = parser.parse_args()
    archive = args.archive
    if archive is None:
        value = os.environ.get("GAUSSCODE_4N_L1_ARCHIVE", "")
        archive = Path(value) if value else None
    if archive is None:
        return skip("set GAUSSCODE_4N_L1_ARCHIVE or --archive to the "
                    "4N_L1_HO_CG_code.zip package")
    if not archive.is_file():
        print(f"benchmark: FAIL: archive not found: {archive}")
        return 1

    failures: list[str] = []
    with tempfile.TemporaryDirectory(prefix="gausscode_bench_4nl1_") as tmp:
        work = Path(tmp)
        with zipfile.ZipFile(archive) as package:
            package.extractall(work)
        env = dict(os.environ)
        env.setdefault("OMP_NUM_THREADS", "8")
        env.setdefault("OPENBLAS_NUM_THREADS", "4")
        try:
            for group in (("local", "separable"), ("range_matched_3NF",),
                          ("harder_3NF",)):
                run_checked([sys.executable, str(work / "run.py"), *group],
                            cwd=work, env=env)
            for group in (("local", "separable"), ("range_matched_3NF",),
                          ("harder_3NF",)):
                run_checked([sys.executable, str(work / "validate.py"), *group],
                            cwd=work, env=env)
            run_checked([sys.executable, str(work / "verify_matched.py")],
                        cwd=work, env=env)
        except (BenchmarkFailure, OSError) as exc:
            print(f"benchmark: FAIL: package execution: {exc}")
            return 1

        try:
            docs = read_doc_csv_block(DOC, "4N_L1_levels.csv")
            generated: list[dict[str, str]] = []
            for filename in ("local_levels.csv",
                             "range_matched_3NF_levels.csv",
                             "harder_3NF_levels.csv"):
                generated.extend(read_csv_rows(work / filename))
            def key(row):
                return (row["model"], row["sector"], int(row["basis"]),
                        row["overlap_cut"], round(float(row["h0_MeV"]), 8))
            doc_map = {key(row): row for row in docs}
            gen_map = {key(row): row for row in generated}
            if set(doc_map) != set(gen_map):
                failures.append(
                    "row keys differ from docs: doc=%d generated=%d missing=%d"
                    % (len(doc_map), len(gen_map),
                       len(set(doc_map) - set(gen_map))))
            max_delta = 0.0
            for item_key, ref in doc_map.items():
                row = gen_map.get(item_key)
                if row is None:
                    continue
                for column in ("E3", "E4_0", "E4_1", "E4_2", "E4_minus_E3"):
                    if ref[column] == "" or row[column] == "":
                        continue
                    delta = abs(float(row[column]) - float(ref[column]))
                    max_delta = max(max_delta, delta)
                    if delta > args.tolerance_mev:
                        failures.append(
                            f"{item_key} {column}: delta {delta:.3e} MeV")
            print(f"4N L=1: compared {len(doc_map)} rows, "
                  f"max |delta|={max_delta:.3e} MeV")
        except (BenchmarkFailure, OSError, ValueError, KeyError) as exc:
            failures.append(f"comparison: {exc}")

    if failures:
        for item in failures[:20]:
            print(f"benchmark: FAIL: {item}")
        return 1
    print("benchmark: 4N L=1 OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
