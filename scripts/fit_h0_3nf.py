#!/usr/bin/env python3
"""Fit the H0 scalar 3NF strength to an H0 reference energy.

Thin standard-library driver around `gausscode-expert solve --stop-at H0
--pair-h0 ... --term 3,KAPPA,STRENGTH`: brackets and bisects one strength
value to match the requested `e0_mev` target. It does not implement any
physics or parse fixture schemas.
"""

import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BINARY = ROOT / "build" / "gausscode-expert"


class FitError(Exception):
    """User-facing fitter error."""


def _resolve_input(value):
    path = Path(value)
    if path.is_absolute():
        return path
    cwd_path = Path.cwd() / path
    if cwd_path.exists():
        return cwd_path.resolve()
    return (ROOT / path).resolve()


def inventory_meta(path):
    """Return (force_set, h0_strength_mev, h0_range_fm) from inventory."""
    try:
        text = Path(path).read_text()
    except OSError as exc:
        raise FitError(f"cannot read inventory {path}: {exc}")
    force_set = None
    h0_strength = None
    h0_range = None
    for raw in text.splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if line.startswith("force_set"):
            if "=" not in line:
                continue
            key, value = line.split("=", 1)
            if key.strip() == "force_set":
                force_set = value.strip()
            continue
        if not line.startswith("term "):
            continue
        fields = {}
        for token in line.split()[1:]:
            if "=" in token:
                key, value = token.split("=", 1)
                fields[key] = value
        if (fields.get("kind") == "NNCommon" and
                fields.get("placement") == "H0"):
            if "strength" in fields:
                try:
                    h0_strength = float(fields["strength"])
                except ValueError:
                    raise FitError(
                        f"invalid nn-h0 strength in inventory: {path}")
            if "range_fm" in fields:
                try:
                    h0_range = float(fields["range_fm"])
                except ValueError:
                    raise FitError(
                        f"invalid nn-h0 range_fm in inventory: {path}")
    return force_set, h0_strength, h0_range


def evaluate(binary, basis, pair_h0, sector, two_mt, trap, kappa, strength,
             root=ROOT):
    """Run one Set-0 expert H0 evaluation and return e0_mev."""
    with tempfile.TemporaryDirectory(prefix="fit_h0_3nf_") as tmp:
        csv_path = Path(tmp) / "out.csv"
        record_path = Path(tmp) / "out.rec"
        command = [
            str(binary), "solve",
            "--basis", str(basis),
            "--pair-h0", str(pair_h0),
            "--term",
            f"3,{format(kappa, '.15g')},{format(strength, '.15g')}",
            "--sector", str(sector),
            "--two-mt", str(two_mt),
            "--omega0", format(float(trap), ".15g"),
            "--stop-at", "H0",
            "--csv", str(csv_path),
            "--record", str(record_path),
        ]
        try:
            completed = subprocess.run(
                command, cwd=str(root), capture_output=True, text=True)
        except OSError as exc:
            raise FitError(f"cannot run gausscode-expert: {exc}")
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout).strip()
            message = (f"gausscode-expert failed (exit "
                       f"{completed.returncode})")
            if detail:
                message += f": {detail}"
            raise FitError(message)
        try:
            with open(csv_path, newline="") as stream:
                rows = list(csv.DictReader(stream))
        except (OSError, csv.Error) as exc:
            raise FitError(f"cannot read output CSV: {exc}")
    if not rows:
        raise FitError("gausscode-expert wrote no CSV rows")
    try:
        return float(rows[0]["e0_mev"])
    except (KeyError, ValueError) as exc:
        raise FitError(f"CSV has no usable e0_mev column: {exc}")


def fit_strength(evaluate_fn, target, initial_step=10.0, tol=1e-6,
                 max_iter=60, max_expand=30):
    """Bracket and bisect strength -> target; return (g, energy, stats)."""
    if not math.isfinite(target):
        raise FitError("target must be finite")
    if not (tol > 0.0) or not math.isfinite(tol):
        raise FitError("tolerance must be positive and finite")
    if not (initial_step > 0.0) or not math.isfinite(initial_step):
        raise FitError("initial step must be positive and finite")
    if max_iter < 1 or max_expand < 0:
        raise FitError("invalid iteration limits")
    calls = 0

    def energy(value):
        nonlocal calls
        calls += 1
        return evaluate_fn(value)

    e0 = energy(0.0)
    if abs(e0 - target) <= tol:
        return 0.0, e0, calls, 0
    direction = 1.0 if e0 < target else -1.0
    a = 0.0
    fa = e0 - target
    step = initial_step
    b = direction * step
    fb = energy(b) - target
    expansions = 0
    while fa * fb > 0.0:
        if expansions >= max_expand:
            raise FitError(
                "could not bracket target; provide a wider range or check "
                "the target")
        step *= 2.0
        a = b
        fa = fb
        b = direction * step
        fb = energy(b) - target
        expansions += 1
    lo, hi = (a, b) if a < b else (b, a)
    fl = fa if a < b else fb
    fr = fb if a < b else fa
    if fl > 0.0 or fr < 0.0:
        raise FitError("target is not bracketed monotonically")
    for iteration in range(1, max_iter + 1):
        mid = 0.5 * (lo + hi)
        emid = energy(mid)
        fm = emid - target
        if abs(fm) <= tol or abs(hi - lo) <= 1e-12 * max(1.0, abs(mid)):
            return mid, emid, calls, iteration
        if fm < 0.0:
            lo, fl = mid, fm
        else:
            hi, fr = mid, fm
    mid = 0.5 * (lo + hi)
    return mid, energy(mid), calls, max_iter


def build_parser():
    parser = argparse.ArgumentParser(
        description="Fit the H0 Scalar3NF strength to an H0 e0_mev target "
                    "using gausscode-expert solve --stop-at H0.")
    parser.add_argument("--inventory", required=True,
                        help="Set-0 force-set inventory file providing the "
                             "NNCommon H0 pair and 3NF kappa/strength basis")
    parser.add_argument("--basis", required=True,
                        help="triton basis fixture file")
    parser.add_argument("--force-set", choices=("0", "1", "2"),
                        help="force set provenance (default: read from "
                             "inventory; the expert path uses explicit terms)")
    parser.add_argument("--kappa",
                        type=float,
                        help="3NF kappa_fm2 (default: 4 / R_H0^2 from "
                             "the inventory nn-h0 range_fm)")
    parser.add_argument("--pair-h0",
                        help="explicit expert --pair-h0 GS,RS,GT,RT override "
                             "(default: inventory NNCommon strength/range_fm, "
                             "SU(4)-common equal singlet/triplet)")
    parser.add_argument("--sector", default="0,1,1,1,1",
                        help="A=3 sector L,twoS,twoJ,twoT,parity")
    parser.add_argument("--two-mt", type=int, default=-1,
                        help="physical twice-M_T (default -1 = 3H)")
    parser.add_argument("--trap", type=float, default=0.0,
                        help="trap hbar*omega0 MeV (default 0 = free space)")
    parser.add_argument("--target", type=float, default=-8.4818,
                        help="target H0 e0_mev in MeV (default -8.4818)")
    parser.add_argument("--tol", type=float, default=1e-6,
                        help="energy stopping tolerance in MeV")
    parser.add_argument("--max-iter", type=int, default=60)
    parser.add_argument("--initial-step", type=float, default=10.0,
                        help="initial strength bracket step in MeV")
    parser.add_argument("--binary",
                        help="native gausscode-expert binary "
                             "(default build/gausscode-expert)")
    return parser


def _normalize_argv(argv):
    """Join --pair-h0 value so negative-leading values work on Python 3.9."""
    raw = list(sys.argv[1:] if argv is None else argv)
    out = []
    index = 0
    while index < len(raw):
        token = raw[index]
        if token == "--pair-h0" and index + 1 < len(raw):
            out.append("--pair-h0=" + raw[index + 1])
            index += 2
            continue
        out.append(token)
        index += 1
    return out


def main(argv=None):
    args = build_parser().parse_args(_normalize_argv(argv))
    try:
        inventory = _resolve_input(args.inventory)
        basis = _resolve_input(args.basis)
        if not inventory.is_file():
            raise FitError(f"inventory not found: {args.inventory}")
        if not basis.is_file():
            raise FitError(f"basis fixture not found: {args.basis}")
        meta_force_set, h0_strength, h0_range = inventory_meta(inventory)
        force_set = args.force_set or meta_force_set
        if force_set not in ("0", "1", "2"):
            raise FitError(
                "force set not found in inventory; pass --force-set")
        kappa = args.kappa
        if kappa is None:
            if h0_range is None or not (h0_range > 0.0):
                raise FitError(
                    "cannot derive kappa from inventory nn-h0 range_fm; "
                    "pass --kappa")
            kappa = 4.0 / (h0_range * h0_range)
        if not (kappa > 0.0) or not math.isfinite(kappa):
            raise FitError("kappa must be positive and finite")
        pair_h0 = args.pair_h0
        if pair_h0 is None:
            if (h0_strength is None or not math.isfinite(h0_strength) or
                    h0_range is None or not (h0_range > 0.0)):
                raise FitError(
                    "cannot derive --pair-h0 from inventory NNCommon "
                    "strength/range_fm; pass --pair-h0")
            pair_h0 = ",".join(format(value, ".15g") for value in (
                h0_strength, h0_range, h0_strength, h0_range))
        binary = (Path(args.binary) if args.binary else DEFAULT_BINARY)
        if not binary.is_absolute():
            binary = (Path.cwd() / binary).resolve()
        if not (binary.is_file() and os.access(binary, os.X_OK)):
            raise FitError(f"gausscode-expert binary not found or not "
                           f"executable: {binary}")
        if not math.isfinite(args.trap) or args.trap < 0.0:
            raise FitError("trap must be non-negative and finite")

        def evaluate_fn(strength):
            return evaluate(binary, basis, pair_h0, args.sector, args.two_mt,
                            args.trap, kappa, strength)

        g, energy, calls, iterations = fit_strength(
            evaluate_fn, args.target, args.initial_step, args.tol,
            args.max_iter)
        source = f"fit-B3H-{abs(args.target):g}MeV"
        print(f"inventory = {inventory}")
        print(f"basis = {basis}")
        print(f"force_set = {force_set}")
        print(f"pair_h0 = {pair_h0}")
        print(f"kappa_fm2 = {format(kappa, '.15g')}")
        # Expert receives explicit terms; inventory remains provenance.
        print(f"target_mev = {format(args.target, '.15g')}")
        print(f"fitted_strength_mev = {format(g, '.15g')}")
        print(f"e0_mev = {format(energy, '.15g')}")
        print(f"evaluations = {calls}")
        print(f"iterations = {iterations}")
        print("term label=3nf-h0 kind=Scalar3NF placement=H0 "
              f"kappa_fm2={format(kappa, '.15g')} "
              f"strength={format(g, '.15g')} regulator=none source={source}")
        return 0
    except FitError as exc:
        print(f"gausscode_fit_h0_3nf: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
