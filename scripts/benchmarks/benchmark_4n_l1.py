#!/usr/bin/env python3
"""Reproduce the trapped 4N L=1 CG benchmarks from committed specifications.

The deterministic basis generator and C++ matrix kernel are vendored in this
directory, so the benchmark reads only
examples/benchmarks/4N_L1_HO_Benchmarks.txt and does not require the external
4N_L1_HO_CG_code.zip archive.
"""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import sys
import tempfile
from itertools import combinations, permutations
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

from common import (ROOT, BenchmarkFailure, read_doc_csv_block, run_checked,
                    skip)

try:
    import numpy as np
    from numpy.ctypeslib import ndpointer
    from scipy.linalg import eigh, null_space
    from threadpoolctl import threadpool_limits
except ImportError as exc:  # pragma: no cover - environment guard
    np = None
    _DEP_IMPORT_ERROR = exc
else:
    _DEP_IMPORT_ERROR = None

DOC = ROOT / "examples" / "benchmarks" / "4N_L1_HO_Benchmarks.txt"
MATRIX_SOURCE = Path(__file__).resolve().with_name("4n_l1_matrix.cpp")
K = 41.4710733
RLOC = 2.06472
MODELS = {
    "local": dict(R=1.77479439, g2=0.0, g3=0.0, gl=-33.80142394),
    "separable": dict(R=1.77479439, g2=-16.95832788, g3=0.0, gl=0.0),
    "range_matched_3NF": dict(R=1.504661831902, g2=-21.156379237759,
                              g3=-3.616018958557, gl=0.0),
    "harder_3NF": dict(R=1.0, g2=-45.531487526673,
                       g3=20.498901102842, gl=0.0),
}
GROUPS = (("local", "separable"), ("range_matched_3NF",), ("harder_3NF",))
BASIS_COUNTS = (480, 960, 1600)
COLUMNS = ("E3", "E4_0", "E4_1", "E4_2", "E4_minus_E3")


def geom(A):
    d = A - 1
    J = np.zeros((A, d))
    for j in range(1, A):
        J[:j, j - 1] = 1 / np.sqrt(j * (j + 1))
        J[j, j - 1] = -np.sqrt(j / (j + 1))
    pairs = np.array([(J[i] - J[j]) / np.sqrt(2)
                      for i, j in combinations(range(A), 2)])
    F2 = np.array([np.vstack((null_space(n[None]).T, n)) for n in pairs])
    F3 = []
    for i, j, k in combinations(range(A), 3):
        q = np.array([(J[i] - J[j]) / np.sqrt(2),
                      (J[i] + J[j] - 2 * J[k]) / np.sqrt(6)])
        F3.append(np.vstack((null_space(q).T, q)))
    return J, pairs, F2, np.array(F3)


def compile_matrix(work: Path) -> Path:
    if not MATRIX_SOURCE.is_file():
        raise BenchmarkFailure(f"missing matrix source: {MATRIX_SOURCE}")
    library = work / "matrix.so"
    compiler = os.environ.get("CXX", "g++")
    run_checked([
        compiler, "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared",
        "-fopenmp", str(MATRIX_SOURCE), "-o", str(library),
    ])
    return library


def matrices(library: Path, B, U, A, L, R):
    J, _, F2, F3 = geom(A)
    p = np.array(list(permutations(range(A))))
    T = J.T @ J[p]
    br = T[None] @ B[:, None] @ T.swapaxes(-1, -2)[None]
    ur = (T[None] @ U[:, None, :, None])[..., 0]
    W = np.ones((1, len(p))) / len(p)
    if A == 4 and L == 1:
        # [4] = S4 and [31] = S3 - S4 rank-one irrep components.
        W = np.vstack((W, (4 * (p[:, -1] == 3) - 1) / len(p)))
    n = len(B)
    out = np.empty((len(W), 6, n, n))
    f = ctypes.CDLL(str(library)).matrices
    ar = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [ctypes.c_int] * 5 + [ar] * 5 + [ctypes.c_double] * 2 + [ar]
    f.restype = None
    f(A - 1, L, n, len(p), len(W),
      *map(np.ascontiguousarray, (br, ur, W, F2, F3)), R, RLOC, out)
    # Normalize each unprojected primitive analytically before conditioning.
    di = np.linalg.det(2 * B) ** (-1.5)
    if L:
        di *= np.einsum("ni,nij,nj->n", U, np.linalg.inv(2 * B), U)
    scale = 1 / np.sqrt(di)
    out *= scale[None, None, :, None]
    out *= scale[None, None, None, :]
    return out


def hmat(data, model, h):
    return (K * data[1] + h * h * data[2] / (2 * K)
            + model["g2"] * data[3] + model["g3"] * data[4]
            + model["gl"] * data[5])


def ortho(data, cut=1e-10):
    diag = np.diag(data[0])
    ix = np.flatnonzero(diag > 1e-11)
    S = data[0][np.ix_(ix, ix)]
    scale = 1 / np.sqrt(diag[ix])
    S = S * scale[:, None] * scale[None, :]
    e, u = eigh(S, driver="evd")
    keep = e > cut * e[-1]
    trans = scale[:, None] * u[:, keep] / np.sqrt(e[keep])
    ops = np.array([trans.T @ d[np.ix_(ix, ix)] @ trans for d in data])
    return (ops + ops.swapaxes(-1, -2)) * 0.5, len(e[keep]), e[0]


def levels(ops, model, hs, num=3):
    return np.array([
        eigh(hmat(ops, model, h), eigvals_only=True,
             subset_by_index=[0, num - 1])
        for h in hs
    ])


def core_basis(R, seed=7231):
    rng = np.random.default_rng(seed)
    _, pairs, _, _ = geom(3)
    I = np.eye(2)
    c = 4 / R**2
    B = [I * h / K for h in np.geomspace(0.20, 200, 40)]
    for h in np.geomspace(1, 140, 20):
        w = h / K
        for f in (0.1, 0.35, 1, 2.3):
            B.append(w * I + f * c * np.outer(pairs[0], pairs[0]))
    for i in range(320):
        if i % 2 == 0:
            w = np.exp(rng.uniform(np.log(0.012), np.log(3 * c), 3))
            B.append(pairs.T @ (w[:, None] * pairs))
        else:
            w = np.exp(rng.uniform(np.log(0.02), np.log(1.7 * c)))
            w2 = np.exp(rng.uniform(np.log(0.01), np.log(2 * c), 3))
            B.append(w * I + pairs.T @ (w2[:, None] * pairs))
    return np.array(B)


def greedy_core(data, models, count):
    diag = np.diag(data[0])
    idx = np.flatnonzero(diag > 1e-11)
    norm = data[0][np.ix_(idx, idx)]
    s = 1 / np.sqrt(diag[idx])
    norm = norm * s[:, None] * s[None, :]
    H = np.array([
        hmat(data, model, h)[np.ix_(idx, idx)] * s[:, None] * s[None, :]
        for model in models for h in (0.0, 1.0, 8.0, 20.0, 60.0)
    ])
    selected = [np.argmin(np.diag(H[0]))]
    for _ in range(count - 1):
        rem = np.setdiff1d(np.arange(len(idx)), selected)
        S = norm[np.ix_(selected, selected)]
        a = np.linalg.solve(S, norm[np.ix_(selected, rem)])
        residual = (np.diag(norm)[rem]
                    - np.sum(a * norm[np.ix_(selected, rem)], axis=0))
        good = residual > 1e-8
        rem = rem[good]
        a = a[:, good]
        residual = residual[good]
        gains = np.zeros(len(rem))
        for ham in H:
            hh = ham[np.ix_(selected, selected)]
            ec, vc = eigh(hh, S, subset_by_index=[0, 0])
            ec = ec[0]
            vc = vc[:, 0]
            bc = ham[np.ix_(selected, rem)]
            co = vc @ (bc - ec * norm[np.ix_(selected, rem)])
            dd = ((np.diag(ham)[rem] - 2 * np.sum(a * bc, axis=0)
                   + np.sum(a * (hh @ a), axis=0)) / residual - ec)
            cs = co**2 / residual
            gains += np.where(
                dd > 0,
                2 * cs / (np.hypot(dd, 2 * np.sqrt(cs)) + dd + 1e-200),
                0.5 * (np.hypot(dd, 2 * np.sqrt(cs)) - dd),
            )
        selected.append(rem[np.argmax(gains)])
    return idx[selected]


def four_basis(R, core, stage_counts=BASIS_COUNTS, seed=2914):
    rng = np.random.default_rng(seed)
    J, pairs, F2, F3 = geom(4)
    d = 3
    I = np.eye(d)
    u0 = J[-1] / np.linalg.norm(J[-1])
    c = 4 / R**2
    B = []
    U = []

    def add(b, u=u0):
        if np.linalg.norm(u) > 1e-9 and np.linalg.eigvalsh(b)[0] > 0:
            B.append(b)
            U.append(u / np.linalg.norm(u))

    # Strong/weak trap oscillator exact N=1 and nearby cubic symmetric L=1.
    hs = np.unique(np.r_[0.5, 1, 2, 4, 8, 12, 20, 40, K * c,
                         np.geomspace(0.25, 230, 18)])
    for h in hs:
        b = h / K * I
        add(b)
        for f in (0.10, -0.10):
            add(b + f * h / K * np.outer(u0, u0))

    # Cluster (3+1) and pair-correlated sources.
    rel = np.geomspace(0.10, 180, 18)

    def cluster(core_b, h):
        b = np.zeros((3, 3))
        b[:2, :2] = core_b
        b[2, 2] = h / K
        return b

    # Deliberate 2+2 trial configurations in dimer-dimer frame.
    q1 = (J[0] - J[1]) / np.sqrt(2)
    q2 = (J[2] - J[3]) / np.sqrt(2)
    s = (J[0] + J[1] - J[2] - J[3]) / 2
    for i in range(3):
        for h in np.geomspace(0.4, 80, 7):
            add((0.25 + 0.6 * i) * c
                * (np.outer(q1, q1) + np.outer(q2, q2))
                + h / K * np.outer(s, s), s)

    # Three nested blocks of cluster and compact sources.
    corecounts = [10, 20, len(core)]

    def source(b, u, frame, n):
        A = frame @ b @ frame.T
        v = frame @ u
        S = 3 - n
        Q = A[S:, S:] + c * np.eye(n)
        C = np.linalg.solve(Q, A[S:, :S])
        bb = np.zeros((3, 3))
        bb[:S, :S] = A[:S, :S] - A[:S, S:] @ C
        bb[S:, S:] = c * np.eye(n)
        uu = np.r_[v[:S] - v[S:] @ C, np.zeros(n)]
        add(frame.T @ bb @ frame, frame.T @ uu)

    prev = 0
    for target, ncore in zip(stage_counts, corecounts):
        # Core times relative widths.
        for b in core[prev:ncore]:
            for h in rel:
                add(cluster(b, h))
        # Pair/triple-projected cluster sources with diffuse relative motion.
        for b in core[prev:min(ncore, prev + 5)]:
            for h in (0.3, 1.2, 5, 20, 80):
                a = cluster(b, h)
                source(a, u0, F2[2], 1)
                source(a, u0, F3[-1], 2)
        prev = ncore
        while len(B) < target:
            i = len(B)
            if i % 4 == 0:
                w = np.exp(rng.uniform(np.log(0.005), np.log(2 * c), 6))
                b = pairs.T @ (w[:, None] * pairs)
            elif i % 4 == 1:
                b = cluster(core[rng.integers(len(core))],
                            np.exp(rng.uniform(np.log(0.1), np.log(160))))
                w = np.exp(rng.uniform(np.log(0.001), np.log(0.8 * c), 3))
                cross = pairs[[2, 4, 5]]
                b = b + cross.T @ (w[:, None] * cross)
            else:
                w = np.exp(rng.uniform(np.log(0.012), np.log(1.7 * c)))
                w2 = np.exp(rng.uniform(np.log(0.004), np.log(1.2 * c), 6))
                b = w * I + pairs.T @ (w2[:, None] * pairs)
            u = (u0 if i % 3 == 0
                 else (J[rng.integers(4)] if i % 3 == 1
                       else rng.normal(size=3)))
            add(b, u)
        assert len(B) == target, (target, len(B))
    return np.array(B), np.array(U)


def run_group(library: Path, group):
    ms = [MODELS[key] for key in group]
    R = ms[0]["R"]
    B3 = core_basis(R)
    mat3 = matrices(library, B3, np.zeros((len(B3), 2)), 3, 0, R)[0]
    core_idx = greedy_core(mat3, ms, 32)
    B, U = four_basis(R, B3[core_idx])
    hs = np.array([0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 20.0, 40.0,
                   K * 4 / R**2])
    op3, _, _ = ortho(mat3, 1e-11)
    E3 = {key: levels(op3, model, hs, 1)[:, 0]
          for key, model in zip(group, ms)}
    data = matrices(library, B, U, 4, 1, R)
    rows = []
    for n in BASIS_COUNTS:
        for i, sector in enumerate(("4", "31")):
            cut = 1e-10
            ops, rank, _ = ortho(data[i, :, :n, :n], cut)
            for key, model in zip(group, ms):
                es = levels(ops, model, hs)
                for h, et, e in zip(hs, E3[key], es):
                    rows.append(dict(
                        model=key, sector=sector, basis=n, rank=rank,
                        overlap_cut=cut, h0_MeV=float(h), E3=float(et),
                        E4_0=float(e[0]), E4_1=float(e[1]),
                        E4_2=float(e[2]), E4_minus_E3=float(e[0] - et),
                    ))
    # Numerical-stability test at the largest size, stricter cutoff.
    for i, sector in enumerate(("4", "31")):
        ops, rank, _ = ortho(data[i], 8e-10)
        for key, model in zip(group, ms):
            es = levels(ops, model, hs, 1)[:, 0]
            for h, e in zip(hs, es):
                rows.append(dict(
                    model=key, sector=sector, basis=BASIS_COUNTS[-1],
                    rank=rank, overlap_cut=8e-10, h0_MeV=float(h), E3=None,
                    E4_0=float(e), E4_1=None, E4_2=None, E4_minus_E3=None,
                ))
    return rows


def row_key(row):
    return (row["model"], str(row["sector"]), int(row["basis"]),
            float(row["overlap_cut"]), round(float(row["h0_MeV"]), 8))


def compare_rows(rows, expected_rows, tolerance):
    failures = []
    gen_map = {row_key(row): row for row in rows}
    doc_map = {row_key(row): row for row in expected_rows}
    if set(doc_map) != set(gen_map):
        failures.append(
            "row keys differ from docs: doc=%d generated=%d missing=%d extra=%d"
            % (len(doc_map), len(gen_map), len(set(doc_map) - set(gen_map)),
               len(set(gen_map) - set(doc_map))))
    max_delta = 0.0
    for key, ref in doc_map.items():
        row = gen_map.get(key)
        if row is None:
            continue
        if int(row["rank"]) != int(ref["rank"]):
            failures.append(
                f"{key} rank: generated {row['rank']} vs docs {ref['rank']}")
        for column in COLUMNS:
            ref_text = ref[column].strip()
            if ref_text == "":
                continue
            value = row[column]
            if value is None:
                failures.append(f"{key} {column}: missing generated value")
                continue
            delta = abs(float(value) - float(ref_text))
            max_delta = max(max_delta, delta)
            if delta > tolerance:
                failures.append(
                    f"{key} {column}: delta {delta:.3e} MeV")
    return failures, max_delta, len(doc_map)


def verify_matched(rows, tolerance):
    failures = []
    for group in GROUPS:
        for name in group:
            model = MODELS[name]
            if model["gl"]:
                continue
            h = 4 * K / model["R"]**2
            for sector, nmin, p2, p3 in (("31", 1, 4.0, 4.0 / 3),
                                         ("4", 3, 3.0, 8.0 / 9)):
                exact = ((4.5 + nmin) * h + p2 * model["g2"]
                         + p3 * model["g3"])
                higher_min = ((4.5 + nmin + 2) * h
                              + 6 * min(model["g2"], 0.0)
                              + 4 * min(model["g3"], 0.0))
                if not higher_min > exact:
                    failures.append(
                        f"{name} [{sector}]: higher-shell bound {higher_min} "
                        f"does not exceed exact {exact}")
                matches = [
                    row for row in rows
                    if row["model"] == name
                    and str(row["sector"]) == sector
                    and int(row["basis"]) == BASIS_COUNTS[-1]
                    and abs(float(row["overlap_cut"]) - 1e-10) < 1e-15
                    and math.isclose(float(row["h0_MeV"]), h)
                ]
                if len(matches) != 1:
                    failures.append(
                        f"{name} [{sector}]: expected one matched-trap row, "
                        f"found {len(matches)}")
                    continue
                value = float(matches[0]["E4_0"])
                delta = abs(value - exact)
                if delta > tolerance:
                    failures.append(
                        f"{name} [{sector}]: matched-trap error "
                        f"{delta:.3e} MeV exceeds {tolerance} MeV")
    return failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tolerance-mev", type=float, default=1e-6)
    parser.add_argument("--matched-tolerance-mev", type=float, default=1e-5)
    args = parser.parse_args()
    if _DEP_IMPORT_ERROR is not None:
        return skip(f"missing Python dependency: {_DEP_IMPORT_ERROR}")

    try:
        expected = read_doc_csv_block(DOC, "4N_L1_levels.csv")
        with tempfile.TemporaryDirectory(prefix="gausscode_bench_4nl1_") as tmp:
            work = Path(tmp)
            library = compile_matrix(work)
            rows = []
            with threadpool_limits(limits=4, user_api="blas"):
                for group in GROUPS:
                    rows.extend(run_group(library, group))
    except (BenchmarkFailure, OSError, ValueError, KeyError,
            np.linalg.LinAlgError) as exc:
        print(f"benchmark: FAIL: {exc}")
        return 1

    failures, max_delta, count = compare_rows(
        rows, expected, args.tolerance_mev)
    failures.extend(verify_matched(rows, args.matched_tolerance_mev))
    if failures:
        for item in failures[:20]:
            print(f"benchmark: FAIL: {item}")
        return 1
    print(f"4N L=1: compared {count} rows, max |delta|={max_delta:.3e} MeV")
    print("benchmark: 4N L=1 OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
