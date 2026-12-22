#!/usr/bin/env python3
"""Tests for scripts/gausscode_run.py (O47, R173)."""

import contextlib
import io
import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "gausscode_run.py"
sys.path.insert(0, str(ROOT / "scripts"))

import gausscode_run as runner  # noqa: E402

FAKE_BINARY = """#!/bin/sh
job="$2"
case "$job" in
  *bad*) echo "fake failure" >&2; exit 3 ;;
esac
out=""
for a in "$@"; do
  case "$a" in
    csv=*) out="${a#csv=}" ;;
  esac
done
if [ -n "$out" ]; then
  printf 'system,channel,energy_mev\\nx,0,-1.0\\n' > "$out"
fi
echo "fake table: $*"
exit 0
"""


def write_fake_binary(path):
    path.write_text(FAKE_BINARY)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP
               | stat.S_IXOTH)


def write_job(path, basis, system="a2", extra=""):
    path.write_text(f"# test job\nsystem = {system}\nbasis = {basis}\n"
                    f"levels = 1\n{extra}")


def run_main(args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = runner.main(args)
    return code, out.getvalue(), err.getvalue()


class RunnerTests(unittest.TestCase):
    def test_presets(self):
        for alias, expected in (
                ("a2", "deuteron.job"), ("deuteron", "deuteron.job"),
                ("a3", "triton.job"), ("triton", "triton.job"),
                ("a4", "alpha.job"), ("alpha", "alpha.job"),
                ("a5", "nalpha.job"), ("nalpha", "nalpha.job"),
                ("a6", "a6.job")):
            slug, path = runner.resolve_target(alias)
            self.assertEqual(slug, alias)
            self.assertEqual(path, ROOT / "examples" / "jobs" / expected)
            self.assertTrue(path.is_file())

    def test_parse_job_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            job = Path(tmp) / "test.job"
            job.write_text("# comment\n"
                           "system = triton\n"
                           "basis = /tmp/a &\n"
                           "  /b\n"
                           "levels = 1\n"
                           "levels = 2\n"
                           "empty =\n"
                           "not a key value line\n")
            values = runner.parse_job_values(job)
            self.assertEqual(values["system"], "triton")
            self.assertEqual(values["basis"], "/tmp/a /b")
            self.assertEqual(values["levels"], "2")
            self.assertNotIn("empty", values)
            merged = runner.apply_overrides(values, ["levels=3", "basis=/x"])
            self.assertEqual(merged["levels"], "3")
            self.assertEqual(merged["basis"], "/x")
            with self.assertRaises(ValueError):
                runner.apply_overrides(values, ["bad"])
            job.write_text("system = a2\nbasis = /tmp/x &\n")
            with self.assertRaises(ValueError):
                runner.parse_job_values(job)

    def test_preflight_missing_basis(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            binary = tmp / "fake_bin"
            write_fake_binary(binary)
            job = tmp / "job.job"
            write_job(job, str(tmp / "missing_basis.txt"))
            out = tmp / "out"
            code, _, err = run_main([str(job), "--out", str(out),
                                     "--binary", str(binary)])
            self.assertEqual(code, 1)
            self.assertIn("missing basis fixture", err)
            self.assertIn("ctest --test-dir build -R ExportFixtures", err)
            self.assertFalse((out / "job").exists())
            summary = json.loads((out / "summary.json").read_text())
            self.assertEqual(summary["targets"][0]["status"],
                             "preflight-failed")

    def test_dry_run_and_job_override(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            binary = tmp / "fake_bin"
            write_fake_binary(binary)
            basis = tmp / "basis.txt"
            basis.write_text("basis\n")
            job = tmp / "custom.job"
            write_job(job, str(basis))
            out = tmp / "out"
            code, stdout, err = run_main(
                ["a2", "--job", str(job), "--out", str(out),
                 "--binary", str(binary), "--dry-run", "levels=2"])
            self.assertEqual(code, 0, err)
            self.assertIn("dry-run: custom", stdout)
            self.assertIn(str(job), stdout)
            self.assertNotIn("deuteron.job", stdout)
            self.assertIn("levels=2", stdout)
            self.assertIn("format=table", stdout)
            self.assertIn("csv=", stdout)
            self.assertFalse(out.exists())

    def test_real_run_outputs_and_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            binary = tmp / "fake_bin"
            write_fake_binary(binary)
            basis = tmp / "basis.txt"
            basis.write_text("basis\n")
            job = tmp / "runme.job"
            write_job(job, str(basis))
            out = tmp / "out"
            code, stdout, err = run_main(
                [str(job), "--out", str(out), "--binary", str(binary),
                 "--record", "--threads", "2", "levels=2"])
            self.assertEqual(code, 0, err)
            self.assertIn("summary: 1 ok, 0 failed", stdout)
            directory = out / "runme"
            self.assertTrue((directory / "output.csv").is_file())
            self.assertTrue((directory / "run.log").is_file())
            self.assertTrue((directory / "command.txt").is_file())
            self.assertEqual((directory / "job.txt").read_text(),
                             job.read_text())
            command_text = (directory / "command.txt").read_text()
            self.assertIn("OPENBLAS_NUM_THREADS=1", command_text)
            self.assertIn("OMP_NUM_THREADS=2", command_text)
            self.assertIn("levels=2", command_text)
            self.assertIn("fake table:", (directory / "run.log").read_text())
            summary = json.loads((out / "summary.json").read_text())
            entry = summary["targets"][0]
            self.assertEqual(entry["status"], "ok")
            self.assertEqual(entry["returncode"], 0)
            self.assertIn("levels=2", entry["command"])

    def test_continue_after_failure_and_fail_fast(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            binary = tmp / "fake_bin"
            write_fake_binary(binary)
            basis = tmp / "basis.txt"
            basis.write_text("basis\n")
            good = tmp / "good.job"
            bad = tmp / "bad.job"
            write_job(good, str(basis))
            write_job(bad, str(basis))
            out = tmp / "out1"
            code, _, err = run_main(
                [str(good), str(bad), "--out", str(out),
                 "--binary", str(binary)])
            self.assertEqual(code, 1)
            self.assertIn("failed", err)
            summary = json.loads((out / "summary.json").read_text())
            self.assertEqual([entry["status"]
                              for entry in summary["targets"]],
                             ["ok", "failed"])
            self.assertTrue((out / "bad" / "run.log").is_file())
            out2 = tmp / "out2"
            code, _, _ = run_main(
                [str(bad), str(good), "--out", str(out2),
                 "--binary", str(binary), "--fail-fast"])
            self.assertEqual(code, 1)
            summary2 = json.loads((out2 / "summary.json").read_text())
            self.assertEqual([entry["status"]
                              for entry in summary2["targets"]],
                             ["failed", "skipped"])
            self.assertFalse((out2 / "good").exists())

    def test_workers_and_env(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            binary = tmp / "fake_bin"
            write_fake_binary(binary)
            basis = tmp / "basis.txt"
            basis.write_text("basis\n")
            first = tmp / "first.job"
            second = tmp / "second.job"
            write_job(first, str(basis))
            write_job(second, str(basis))
            out = tmp / "out"
            code, _, err = run_main(
                [str(first), str(second), "--out", str(out),
                 "--binary", str(binary), "--workers", "2"])
            self.assertEqual(code, 0, err)
            summary = json.loads((out / "summary.json").read_text())
            self.assertEqual([entry["status"]
                              for entry in summary["targets"]],
                             ["ok", "ok"])
            command_text = (out / "first" / "command.txt").read_text()
            self.assertIn("OMP_NUM_THREADS=1", command_text)

    def test_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            job = tmp / "job.job"
            job.write_text("system = a2\nbasis = /tmp/x\n")
            code, _, err = run_main(
                [str(job), "--dry-run", "--binary", str(tmp / "missing")])
            self.assertEqual(code, 2)
            self.assertIn("missing gausscode binary", err)
            code, _, err = run_main(["--dry-run"])
            self.assertEqual(code, 2)
            self.assertIn("give a preset target", err)
            binary = tmp / "fake_bin"
            write_fake_binary(binary)
            code, _, err = run_main([str(job), "--binary", str(binary)])
            self.assertEqual(code, 2)
            self.assertIn("--out DIR is required", err)

    def test_no_legacy_import(self):
        self.assertNotIn("fewbody_cg", SCRIPT.read_text())


if __name__ == "__main__":
    unittest.main()
