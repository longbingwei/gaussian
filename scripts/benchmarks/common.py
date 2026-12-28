"""Shared helpers for the optional documentation-benchmark test suite."""

from __future__ import annotations

import csv
import hashlib
import os
import re
import struct
import subprocess
from pathlib import Path
from typing import Iterable

ROOT = Path(__file__).resolve().parents[2]
SKIP_RETURN_CODE = 77


class BenchmarkFailure(RuntimeError):
    pass


def run_checked(command: Iterable[str], *, cwd: Path | None = None,
                env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    command = [str(part) for part in command]
    completed = subprocess.run(
        command,
        cwd=str(cwd) if cwd is not None else None,
        env=env,
        text=True,
        capture_output=True,
    )
    if completed.returncode != 0:
        raise BenchmarkFailure(
            "command failed (exit %d): %s\nstdout:\n%s\nstderr:\n%s"
            % (completed.returncode, " ".join(command),
               completed.stdout, completed.stderr)
        )
    return completed


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_doc_csv_block(doc: Path, name: str) -> list[dict[str, str]]:
    text = Path(doc).read_text()
    match = re.search(
        rf"BEGIN CSV {re.escape(name)}\n(.*?)\nEND CSV {re.escape(name)}",
        text,
        re.DOTALL,
    )
    if not match:
        raise BenchmarkFailure(f"missing CSV block {name} in {doc}")
    return list(csv.DictReader(match.group(1).splitlines()))


def parse_fixture(path: Path) -> tuple[list[str], list[str], list[str], list[str]]:
    """Return (header_with_widths, width_rows, direction_rows, tail).

    The returned header ends with the `widths` line; tail starts after the
    `directions` rows (for v4 fixtures it contains `expected`).
    """
    lines = Path(path).read_text().splitlines()
    if "widths" not in lines or "directions" not in lines:
        raise BenchmarkFailure(f"fixture lacks widths/directions: {path}")
    wi = lines.index("widths")
    di = lines.index("directions")
    shapes = None
    for line in lines[:wi]:
        if line.startswith("shapes "):
            shapes = int(line.split()[1])
    if shapes is None:
        raise BenchmarkFailure(f"fixture lacks shapes count: {path}")
    widths = lines[wi + 1:di]
    directions = lines[di + 1:di + 1 + shapes]
    if len(widths) != shapes or len(directions) != shapes:
        raise BenchmarkFailure(
            f"fixture shape block mismatch in {path}: "
            f"shapes={shapes}, widths={len(widths)}, directions={len(directions)}"
        )
    return lines[:wi + 1], widths, directions, lines[di + 1 + shapes:]


def basis_hash(widths: list[list[float]],
               directions: list[list[float]]) -> str:
    """Match the fixture basis hash: little-endian f8 widths then directions."""
    payload = bytearray()
    for row in widths:
        payload.extend(struct.pack("<%dd" % len(row), *row))
    for row in directions:
        payload.extend(struct.pack("<%dd" % len(row), *row))
    return hashlib.sha256(payload).hexdigest()


def write_fixture_variant(source: Path, destination: Path,
                          width_scale: float = 1.0,
                          shape_count: int | None = None,
                          replace_header: dict[str, str] | None = None) -> None:
    """Write a scaled/truncated copy of a fixture with a fresh basis hash."""
    header, width_rows, direction_rows, tail = parse_fixture(source)
    if shape_count is None:
        shape_count = len(width_rows)
    if not (1 <= shape_count <= len(width_rows)):
        raise BenchmarkFailure(f"invalid shape count {shape_count}")
    widths = [[float(value) * width_scale for value in row.split()]
              for row in width_rows[:shape_count]]
    directions = [[float(value) for value in row.split()]
                  for row in direction_rows[:shape_count]]
    replacements = replace_header or {}
    replacements.setdefault("shapes", f"shapes {shape_count}")
    digest = basis_hash(widths, directions)
    replacements.setdefault("basis_hash", f"basis_hash {digest}")
    out: list[str] = []
    for line in header:
        key = line.split(None, 1)[0] if line.strip() else ""
        if key == "shapes":
            out.append(replacements["shapes"])
        elif key == "basis_hash":
            out.append(replacements["basis_hash"])
        elif key in replacements:
            out.append(replacements[key])
        else:
            out.append(line)
    out.extend(" ".join(repr(value) for value in row) for row in widths)
    out.append("directions")
    out.extend(" ".join(repr(value) for value in row) for row in directions)
    out.extend(tail)
    destination.write_text("\n".join(out) + "\n")


def replace_fixture_physconst(path: Path, mass_n: float) -> None:
    lines = path.read_text().splitlines()
    out: list[str] = []
    for line in lines:
        if line.startswith("physconst "):
            line = re.sub(r"mN=[^ ]+", f"mN={mass_n:.17g}", line)
        out.append(line)
    path.write_text("\n".join(out) + "\n")


def fail(message: str) -> int:
    print(f"benchmark: FAIL: {message}")
    return 1


def skip(message: str) -> int:
    print(f"benchmark: SKIP: {message}")
    return SKIP_RETURN_CODE
