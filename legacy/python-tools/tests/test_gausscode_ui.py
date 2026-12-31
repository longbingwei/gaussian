#!/usr/bin/env python3
"""Tests for the deuteron-first Python UI (R191, O55).

Standard-library unittest with fake native binaries; the tests do not
depend on a built `build/` tree or generated fixtures.  Real-binary
behaviour is covered by the native TestCgv2Cli job-command tests.
"""

import contextlib
import dataclasses
import io
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from gausscode_ui import __main__ as ui_main  # noqa: E402
from gausscode_ui import (  # noqa: E402
    a3, basis, deps, deuteron, interactive, job, render, run)

SET0_JOB = ROOT / "examples" / "force-sets" / "set0" / "deuteron.job"
SET1_JOB = ROOT / "examples" / "force-sets" / "set1" / "deuteron.job"
SET2_JOB = ROOT / "examples" / "force-sets" / "set2" / "deuteron.job"

FORCE_SET_CSV = (
    "channel,e0_mev,e1_mev,e2_mev,cumulative_mev,matter_radius_fm,"
    "delta_matter_radius_fm,point_proton_radius_fm,charge_radius_fm,"
    "delta_charge_radius_fm,pair_h0,pair_w1\n"
    "1S0,-1.7320140142485791,-4.81016373379207,-1.6795240695036349,"
    "-8.221701817544284,1.9771003077897762,-0.6981636559612908,"
    "1.9771003077897762,2.129191998805561,-0.6482926762185137,"
    "\"common:-17.0,range:2.0\",\"singlet:-12.0,triplet:-6.0,range:1.7\"\n"
    "3S1,-1.7320140142485791,-2.463045905082972,-0.45606012910340715,"
    "-4.651120048434958,1.9771003077897762,-0.35193865224824405,"
    "1.9771003077897762,2.129191998805561,-0.3274713331514744,"
    "\"common:-17.0,range:2.0\",\"singlet:-12.0,triplet:-6.0,range:1.7\"\n"
)
DENSE_CSV = (
    "channel,h0_mev,energy_mev,matter_radius_fm,charge_radius_fm,force,"
    "range_fm,strength_mev\n"
    "1S0,0.0,-2.224,1.977,2.129,separable,1.77,-16.96\n"
    "3S1,0.0,-2.224,1.977,2.129,separable,1.77,-16.96\n"
)


def call_cli(argv):
    out, err = io.StringIO(), io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = ui_main.main(argv)
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 2
    return code, out.getvalue(), err.getvalue()


def make_fake_basis(directory, exit_code=0):
    directory = Path(directory)
    args_log = directory / "basis_args.log"
    binary = directory / "fake_gausscode"
    lines = [
        "#!/bin/sh",
        f'printf "%s|cwd=%s\\n" "$*" "$PWD" >> "{args_log}"',
        'if [ "$1" = "basis" ]; then',
        '  out=""',
        '  prev=""',
        '  for arg in "$@"; do',
        '    if [ "$prev" = "--out" ]; then out="$arg"; fi',
        '    prev="$arg"',
        '  done',
        f"  if [ {exit_code} -ne 0 ]; then",
        '    echo "fake basis failure" >&2',
        f"    exit {exit_code}",
        "  fi",
        "  printf '# fake basis %s\\n' \"$*\" > \"$out\"",
        "  exit 0",
        "fi",
        "exit 2",
    ]
    binary.write_text("\n".join(lines) + "\n")
    binary.chmod(0o755)
    return binary, args_log


def make_fake(directory, csv_text=FORCE_SET_CSV,
              probe_text="force_set: 0\ncapability: ok\n", probe_exit=0,
              run_exit=0, record_text="record: mode=cgv2 status=ok\n"):
    directory = Path(directory)
    args_log = directory / "fake_args.log"
    probe_file = directory / "fake_probe.txt"
    probe_file.write_text(probe_text)
    csv_file = directory / "fake_csv.txt"
    csv_file.write_text(csv_text)
    record_file = directory / "fake_record.txt"
    record_file.write_text(record_text)
    binary = directory / "fake_gausscode"
    lines = [
        "#!/bin/sh",
        f'printf "%s|cwd=%s\\n" "$*" "$PWD" >> "{args_log}"',
        'if [ "$1" = "manybody" ]; then',
        "  printf 'h0_3nf = none\\nh0_4nf = none\\n"
        "w1_3nf = 2.0,-4.0\\nw1_4nf = 1.2,1.5\\n'",
        "  exit 0",
        "fi",
        'if [ "$1" = "defaults" ]; then',
        '  setnum="0"',
        '  prev=""',
        '  for arg in "$@"; do',
        '    if [ "$prev" = "--force-set" ]; then setnum="$arg"; fi',
        '    case "$arg" in --force-set=*) '
        'setnum="${arg#--force-set=}" ;; esac',
        '    prev="$arg"',
        '  done',
        '  if [ "$setnum" = "2" ]; then',
        "    printf 'force_set = 2\\npair_h0_singlet_a_fm = -23.739\\n"
        "pair_h0_singlet_re_fm = 2.68\\npair_h0_triplet_a_fm = 5.42\\n"
        "pair_h0_triplet_re_fm = 1.753\\n'",
        "  else",
        "    printf 'force_set = %s\\npair_h0_a_fm = 14.04720563349528\\n"
        "pair_h0_re_fm = 2.2165\\n' \"$setnum\"",
        "  fi",
        "  exit 0",
        "fi",
        'for arg in "$@"; do',
        '  if [ "$arg" = "--check" ]; then',
        f'    cat "{probe_file}"',
        f"    exit {probe_exit}",
        "  fi",
        "done",
        'csv=""',
        'rec=""',
        'for arg in "$@"; do',
        '  case "$arg" in',
        '    csv=*) csv="${arg#csv=}" ;;',
        '    record=*) rec="${arg#record=}" ;;',
        "  esac",
        "done",
    ]
    if run_exit == 0:
        lines += [
            f'cat "{csv_file}" > "$csv"',
            f'cat "{record_file}" > "$rec"',
        ]
    else:
        lines.append('echo "fake native failure" >&2')
    lines.append(f"exit {run_exit}")
    binary.write_text("\n".join(lines) + "\n")
    binary.chmod(0o755)
    return binary, args_log


class ScriptedInput:
    def __init__(self, answers):
        self.answers = iter(answers)
        self.prompts = []

    def __call__(self, prompt=""):
        self.prompts.append(prompt)
        try:
            return next(self.answers)
        except StopIteration:
            raise EOFError


class UIBase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name).resolve()

    def write_text(self, name, text):
        path = self.tmp / name
        path.write_text(text)
        return path

    def deuteron_job_text(self, **overrides):
        values = job.read_job(SET0_JOB)
        values.update(overrides)
        return "".join(f"{key} = {value}\n" for key, value in values.items())


class TestHelpAndUsage(UIBase):
    def test_help_every_command(self):
        commands = [
            ["--help"],
            ["describe", "--help"],
            ["run", "--help"],
            ["deuteron", "--help"],
            ["deuteron", "new", "--help"],
            ["interactive", "--help"],
            ["a3", "--help"],
            ["a3", "new", "--help"],
            ["a3", "interactive", "--help"],
            ["basis", "--help"],
            ["basis", "list", "--help"],
            ["basis", "check", "--help"],
            ["basis", "create", "--help"],
            ["basis", "refresh", "--help"],
            ["basis", "import", "--help"],
        ]
        for argv in commands:
            code, out, _ = call_cli(argv)
            self.assertEqual(code, 0, argv)
            self.assertIn("usage:", out, argv)
        code, out, _ = call_cli(["--help"])
        self.assertIn("describe", out)
        self.assertIn("deuteron", out)
        self.assertIn("gausscode_ui.py run examples/force-sets/set0/deuteron.job",
                      out)

    def test_no_command_and_empty_deuteron(self):
        code, _, err = call_cli([])
        self.assertEqual(code, 2)
        self.assertIn("usage:", err)
        code, _, err = call_cli(["deuteron"])
        self.assertEqual(code, 2)
        self.assertIn("usage:", err)


class TestJobReader(UIBase):
    def test_comments_continuation_last_wins(self):
        path = self.write_text(
            "test.job",
            "# comment\n"
            "system = deuteron # trailing comment\n"
            "basis = a &\n"
            "  b\n"
            "inventory = first\n"
            "inventory = second\n"
            "noequals line\n"
            "empty =\n"
        )
        values = job.read_job(path)
        self.assertEqual(values["system"], "deuteron")
        self.assertEqual(values["basis"], "a b")
        self.assertEqual(values["inventory"], "second")
        self.assertNotIn("noequals line", values)
        self.assertEqual(set(values), {"system", "basis", "inventory"})


class TestDiscovery(UIBase):
    def test_committed_deuteron_jobs(self):
        binary, _ = make_fake(self.tmp)
        for set_number, path in (("0", SET0_JOB), ("1", SET1_JOB),
                                 ("2", SET2_JOB)):
            plan = deps.inspect_job(str(path), binary=str(binary),
                                    probe=False)
            self.assertEqual(plan.backend, "cgv2")
            self.assertEqual(plan.system, "deuteron")
            self.assertTrue(plan.ok)
            roles = [(dep.role, str(dep.path)) for dep in plan.deps]
            self.assertIn(
                ("basis fixture",
                 str(ROOT / "examples/force-sets/toy-bases/deuteron.txt")),
                roles)
            self.assertIn(
                ("inventory",
                 str(ROOT / f"examples/force-sets/set{set_number}/"
                            "deuteron.inv")),
                roles)
            self.assertIn(
                ("table",
                 str(ROOT / "examples/force-sets/tables/contact.txt")),
                roles)
            table_paths = [dep.path for dep in plan.deps
                           if dep.role == "table"]
            if set_number == "1":
                self.assertIn(
                    ROOT / "examples/force-sets/set1/nn_w1.txt",
                    table_paths)
            for dep in plan.deps:
                self.assertEqual(len(dep.sha256), 64)

    def test_nn_table_w1_override_listed(self):
        path = self.write_text(
            "job.txt",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set1/deuteron.inv\n"
            "force_set = 1\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n"
            "nn_table_w1 = examples/force-sets/set1/nn_w1.txt\n")
        binary, _ = make_fake(self.tmp)
        plan = deps.inspect_job(str(path), binary=str(binary), probe=False)
        roles = [(dep.role, dep.path) for dep in plan.deps]
        self.assertIn(("w1 table override",
                       ROOT / "examples/force-sets/set1/nn_w1.txt"), roles)

    def test_describe_probe_and_exit_codes(self):
        binary, args_log = make_fake(
            self.tmp, probe_text="force_set: 0\ncapability: ok\n")
        code, out, _ = call_cli(
            ["describe", str(SET0_JOB), "--binary", str(binary)])
        self.assertEqual(code, 0)
        self.assertIn("backend: cgv2", out)
        self.assertIn("basis fixture", out)
        self.assertIn("job: examples/force-sets/set0/deuteron.job", out)
        fixture_hash = deps.sha256_file(
            ROOT / "examples/force-sets/toy-bases/deuteron.txt")
        self.assertIn("sha256=" + fixture_hash[:12] + "...", out)
        self.assertNotIn(fixture_hash, out)
        self.assertIn("force_set: 0", out)
        self.assertIn("preflight: ok", out)
        self.assertIn("job examples/force-sets/set0/deuteron.job --check",
                      out)
        lines = args_log.read_text().splitlines()
        self.assertEqual(len(lines), 1)
        self.assertEqual(
            lines[0],
            f"job {SET0_JOB} --check|cwd={ROOT}")

    def test_describe_probe_guard_wrong_binary(self):
        # A binary that ignores --check and prints CSV must never count as ok.
        binary, _ = make_fake(self.tmp, probe_text=FORCE_SET_CSV, probe_exit=0)
        code, out, _ = call_cli(
            ["describe", str(SET0_JOB), "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("unsupported binary", out)
        self.assertIn("does not support 'job --check'", out)
        self.assertIn("preflight: failed", out)

    def test_describe_probe_failure(self):
        binary, _ = make_fake(
            self.tmp, probe_text="capability: broken\n", probe_exit=2)
        code, out, _ = call_cli(
            ["describe", str(SET0_JOB), "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("capability: broken", out)
        self.assertIn("cgv2 job --check failed", out)
        self.assertIn("preflight: failed", out)

    def test_no_probe_and_missing_binary_hint(self):
        missing = self.tmp / "missing_binary"
        code, out, _ = call_cli(
            ["describe", str(SET0_JOB), "--no-probe", "--binary",
             str(missing)])
        self.assertEqual(code, 2)
        self.assertIn("MISSING", out)
        self.assertIn("cmake --build build --target gausscode-cgv2", out)
        self.assertIn("probe: skipped (disabled by --no-probe)", out)

    def test_missing_fixture_hint_and_skipped_probe(self):
        job_path = self.write_text(
            "job.txt",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/missing.txt\n"
            "inventory = examples/force-sets/set0/deuteron.inv\n"
            "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n")
        binary, args_log = make_fake(self.tmp)
        code, out, _ = call_cli(
            ["describe", str(job_path), "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("missing basis fixture", out)
        self.assertIn("ctest --test-dir build -R ExportFixtures", out)
        self.assertIn("probe: skipped (required inputs missing)", out)
        self.assertFalse(args_log.exists())

    def test_describe_options_problem_layout_and_relative_paths(self):
        binary, _ = make_fake(self.tmp)
        code, out, _ = call_cli(
            ["describe", str(SET0_JOB), "--no-probe", "--binary",
             str(binary)])
        self.assertEqual(code, 0)
        self.assertIn(
            "options:\n"
            "  system = deuteron\n"
            "  basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "  inventory = examples/force-sets/set0/deuteron.inv\n",
            out)
        self.assertNotIn("options: system", out)
        absolute_fixture = ROOT / "examples/force-sets/toy-bases/deuteron.txt"
        abs_job = self.write_text(
            "abs_basis.job",
            self.deuteron_job_text(basis=str(absolute_fixture)))
        code, out, _ = call_cli(
            ["describe", str(abs_job), "--no-probe", "--binary",
             str(binary)])
        self.assertEqual(code, 0)
        self.assertIn(
            "  basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "  inventory = examples/force-sets/set0/deuteron.inv\n", out)
        missing_job = self.write_text(
            "missing.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/missing.txt\n"
            "inventory = examples/force-sets/set0/deuteron.inv\n"
            "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n")
        code, out, _ = call_cli(
            ["describe", str(missing_job), "--no-probe", "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn(
            "problem: missing basis fixture: "
            "examples/force-sets/toy-bases/missing.txt", out)
        plan = deps.inspect_job(str(missing_job), binary=str(binary),
                                probe=False)
        full = render.render_manifest(plan, include_probe=False)
        self.assertIn(
            "problem: missing basis fixture: " +
            str(ROOT / "examples/force-sets/toy-bases/missing.txt"), full)
        code, _, err = call_cli(
            ["run", str(missing_job), "--out", str(self.tmp / "never"),
             "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn(
            "missing basis fixture: examples/force-sets/toy-bases/missing.txt",
            err)

    def test_dense_backend_rule_and_nn_table(self):
        job_path = self.write_text(
            "dense.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "nn_table = examples/force-sets/set1/nn_w1.txt\n"
            "omega0 = 0.0\nlevels = 1\n")
        binary, _ = make_fake(self.tmp, csv_text=DENSE_CSV)
        plan = deps.inspect_job(str(job_path), binary=str(binary), probe=False)
        self.assertEqual(plan.backend, "cgv1")
        roles = [(dep.role, dep.path) for dep in plan.deps]
        self.assertIn(("nn table",
                       ROOT / "examples/force-sets/set1/nn_w1.txt"), roles)
        code, out, _ = call_cli(
            ["describe", str(job_path), "--no-probe", "--binary",
             str(binary)])
        self.assertEqual(code, 0)
        self.assertIn("backend: cgv1", out)
        self.assertIn(
            "probe: skipped (not available for cgv1 dense jobs)", out)

    def test_unsupported_system_and_state_rejected(self):
        binary, _ = make_fake(self.tmp)
        helium = self.write_text(
            "helium.job",
            "system = helium\n"
            "basis = examples/force-sets/toy-bases/triton.txt\n"
            "inventory = examples/force-sets/set0/set0.inv\n"
            "force_set = 0\nomega0 = 0.0\nlevels = 1\n")
        code, _, err = call_cli(
            ["describe", str(helium), "--no-probe", "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("system 'helium' is not supported by the UI yet", err)
        state_job = self.write_text(
            "state.job",
            self.deuteron_job_text() + "state = state.txt\n")
        code, _, err = call_cli(
            ["describe", str(state_job), "--no-probe", "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("job key 'state' is not supported by the UI yet", err)

    def test_job_path_repo_root_fallback_from_foreign_cwd(self):
        binary, _ = make_fake(self.tmp)
        previous = Path.cwd()
        try:
            os.chdir(self.tmp)
            code, out, err = call_cli(
                ["describe", "examples/force-sets/set0/deuteron.job",
                 "--no-probe", "--binary", str(binary)])
        finally:
            os.chdir(previous)
        self.assertEqual(code, 0, err)
        self.assertIn("job: examples/force-sets/set0/deuteron.job", out)
        code, _, err = call_cli(
            ["describe", "examples/force-sets/set0/missing.job",
             "--no-probe", "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("job file not found", err)

    def test_dense_missing_binary_hint_and_launcher(self):
        job_path = self.write_text(
            "dense.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "omega0 = 0.0\nlevels = 1\n")
        missing = self.tmp / "missing_binary"
        code, out, _ = call_cli(
            ["describe", str(job_path), "--no-probe", "--binary",
             str(missing)])
        self.assertEqual(code, 2)
        self.assertIn("cmake --build build --target gausscode-cgv1", out)
        binary, _ = make_fake(self.tmp)
        launcher = SCRIPTS / "gausscode_ui.py"
        self.assertTrue(os.access(launcher, os.X_OK))
        completed = subprocess.run(
            [sys.executable, str(launcher), "describe", str(SET0_JOB),
             "--no-probe", "--binary", str(binary)],
            cwd=str(self.tmp), capture_output=True, text=True)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("job: examples/force-sets/set0/deuteron.job",
                      completed.stdout)
        self.assertIn("preflight: ok", completed.stdout)


class TestRun(UIBase):
    def test_run_outputs_command_and_cwd(self):
        binary, args_log = make_fake(self.tmp)
        out_dir = self.tmp / "run0"
        code, out, err = call_cli(
            ["run", str(SET0_JOB), "--out", str(out_dir), "--binary",
             str(binary)])
        self.assertEqual(code, 0, err)
        for name in ("job.txt", "manifest.txt", "run.log", "out.csv",
                     "out.rec"):
            self.assertTrue((out_dir / name).is_file(), name)
        self.assertEqual((out_dir / "job.txt").read_text(),
                         SET0_JOB.read_text())
        manifest = (out_dir / "manifest.txt").read_text()
        self.assertIn(f"job: {SET0_JOB}", manifest)
        fixture_hash = deps.sha256_file(
            ROOT / "examples/force-sets/toy-bases/deuteron.txt")
        self.assertIn(f"sha256={fixture_hash}", manifest)
        self.assertIn("run command:", manifest)
        self.assertIn("preflight: ok", manifest)
        self.assertIn("run: exit 0", manifest)
        self.assertIn("result: ok", manifest)
        self.assertIn("csv: written", manifest)
        self.assertNotIn("probe:", manifest)
        command, cwd = args_log.read_text().strip().split("|cwd=", 1)
        self.assertEqual(
            command,
            f"job {SET0_JOB} csv={out_dir / 'out.csv'} "
            f"record={out_dir / 'out.rec'} format=table")
        self.assertEqual(cwd, str(ROOT))
        self.assertIn("saved:", out)
        self.assertIn("channel: 1S0", out)
        self.assertIn("E0_MeV: -1.7320140142485791", out)
        self.assertIn("stop level: W2", out)
        self.assertNotIn("H0 a/r_e:", out)

    def test_run_summary_shows_pair_observables_from_record(self):
        record = ("record: mode=cgv2 "
                  "pair_observables=h0:common:a=6.424212294744346,"
                  "re=2.5688938135944013 status=ok\n")
        binary, _ = make_fake(self.tmp, record_text=record)
        out_dir = self.tmp / "run-obs"
        code, out, err = call_cli(
            ["run", str(SET0_JOB), "--out", str(out_dir), "--binary",
             str(binary)])
        self.assertEqual(code, 0, err)
        line = ("H0 a/r_e: a = 6.424212294744346 fm, "
                "r_e = 2.5688938135944013 fm\n")
        self.assertEqual(out.count(line), 2)
        self.assertIn(
            "pair_W1: g_s = -12.0 MeV, g_t = -6.0 MeV, R = 1.7 fm\n" + line,
            out)

    def test_run_overrides_job_output_keys(self):
        binary, _ = make_fake(self.tmp)
        outside_csv = self.tmp / "outside.csv"
        outside_rec = self.tmp / "outside.rec"
        job_path = self.write_text(
            "job.txt",
            self.deuteron_job_text(csv=str(outside_csv),
                                   record=str(outside_rec)))
        out_dir = self.tmp / "run1"
        code, _, err = call_cli(
            ["run", str(job_path), "--out", str(out_dir), "--binary",
             str(binary)])
        self.assertEqual(code, 0, err)
        self.assertTrue((out_dir / "out.csv").is_file())
        self.assertTrue((out_dir / "out.rec").is_file())
        self.assertFalse(outside_csv.exists())
        self.assertFalse(outside_rec.exists())

    def test_run_refuses_existing_directory_and_force(self):
        binary, _ = make_fake(self.tmp)
        out_dir = self.tmp / "run2"
        out_dir.mkdir()
        (out_dir / "keep.txt").write_text("x")
        code, _, err = call_cli(
            ["run", str(SET0_JOB), "--out", str(out_dir), "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("already exists", err)
        code, _, err = call_cli(
            ["run", str(SET0_JOB), "--out", str(out_dir), "--force",
             "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertTrue((out_dir / "out.csv").is_file())

    def test_run_failure_prints_log_tail(self):
        binary, _ = make_fake(self.tmp, run_exit=3)
        out_dir = self.tmp / "run3"
        code, out, _ = call_cli(
            ["run", str(SET0_JOB), "--out", str(out_dir), "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("run failed (exit 3)", out)
        self.assertIn("fake native failure", out)
        self.assertTrue((out_dir / "run.log").is_file())
        manifest = (out_dir / "manifest.txt").read_text()
        self.assertIn("run: exit 3", manifest)
        self.assertIn("result: failed", manifest)
        self.assertIn("csv: missing", manifest)

    def test_relative_out_resolves_against_caller_cwd(self):
        binary, _ = make_fake(self.tmp)
        caller = self.tmp / "caller"
        caller.mkdir()
        previous = Path.cwd()
        try:
            os.chdir(caller)
            code, out, err = call_cli(
                ["run", str(SET0_JOB), "--out", "relative-run", "--binary",
                 str(binary)])
        finally:
            os.chdir(previous)
        self.assertEqual(code, 0, err)
        self.assertTrue((caller / "relative-run" / "out.csv").is_file())

    def test_default_run_dir_naming(self):
        path = run.default_run_dir(SET0_JOB)
        self.assertEqual(path.parent, ROOT / "runs")
        self.assertTrue(path.name.startswith("set0-deuteron-"))
        self.assertEqual(len(path.name.rsplit("-", 1)[-1]), 6)

    def test_dense_run_summary(self):
        binary, _ = make_fake(self.tmp, csv_text=DENSE_CSV)
        job_path = self.write_text(
            "dense.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "omega0 = 0.0\nlevels = 1\n")
        out_dir = self.tmp / "dense-run"
        code, out, err = call_cli(
            ["run", str(job_path), "--out", str(out_dir), "--binary",
             str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn("E_MeV", out)
        self.assertIn("separable", out)
        self.assertNotIn("stop level:", out)


class TestNew(UIBase):
    def test_new_stdout_header_and_keys(self):
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "1", "--stop-at", "W1",
             "--no-default-targets"])
        self.assertEqual(code, 0, err)
        header = [line for line in out.splitlines()
                  if line.startswith("#")]
        self.assertTrue(header)
        self.assertTrue(all(line.startswith("#") for line in header))
        self.assertIn(
            "# template: examples/force-sets/set1/deuteron.job", header)
        self.assertTrue(any(
            line.startswith("# basis fixture: "
                            "examples/force-sets/bases/deuteron.txt "
                            "sha256=") for line in header))
        self.assertTrue(any(
            line.startswith("# inventory: examples/force-sets/set1/"
                            "deuteron.inv sha256=") for line in header))
        self.assertTrue(any(
            line.startswith("# table: examples/force-sets/set1/nn_w1.txt")
            for line in header))
        path = self.write_text("new.job", out)
        values = job.read_job(path)
        self.assertEqual(values["force_set"], "1")
        self.assertEqual(values["inventory"],
                         "examples/force-sets/set1/deuteron.inv")
        self.assertEqual(values["stop_at"], "W1")
        self.assertEqual(values["omega0"], "0.5")
        self.assertEqual(values["no_w1_3nf"], "yes")
        self.assertEqual(values["no_w1_4nf"], "yes")
        self.assertEqual(values["levels"], "1")
        self.assertNotIn("overlap_tolerance", values)

    def test_new_options_out_and_overwrite(self):
        out_path = self.tmp / "custom.job"
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "2", "--inventory",
             "examples/force-sets/set2/deuteron.inv", "--basis",
             "examples/force-sets/toy-bases/deuteron.txt", "--trap", "2.0",
             "--stop-at", "H0", "--overlap-tolerance", "1e-6",
             "--no-default-targets", "--out", str(out_path)])
        self.assertEqual(code, 0, err)
        self.assertIn("wrote", out)
        launcher = ("./scripts/gausscode_ui.py"
                    if Path.cwd().resolve() == ROOT
                    else str(SCRIPTS / "gausscode_ui.py"))
        self.assertIn(f"next: {launcher} describe {out_path}", out)
        values = job.read_job(out_path)
        self.assertEqual(values["force_set"], "2")
        self.assertEqual(values["omega0"], "2.0")
        self.assertEqual(values["stop_at"], "H0")
        self.assertEqual(values["overlap_tolerance"], "1e-6")
        code, _, err = call_cli(
            ["deuteron", "new", "--out", str(out_path),
             "--no-default-targets"])
        self.assertEqual(code, 2)
        self.assertIn("already exists", err)
        code, _, err = call_cli(
            ["deuteron", "new", "--out", str(out_path), "--force",
             "--no-default-targets"])
        self.assertEqual(code, 0, err)

    def test_new_invalid_values(self):
        code, _, err = call_cli(["deuteron", "new", "--trap", "-1"])
        self.assertEqual(code, 2)
        self.assertIn("non-negative", err)
        code, _, err = call_cli(
            ["deuteron", "new", "--overlap-tolerance", "0"])
        self.assertEqual(code, 2)
        self.assertIn("positive", err)
        code, _, _ = call_cli(["deuteron", "new", "--stop-at", "W9"])
        self.assertEqual(code, 2)
        missing = self.tmp / "missing_dir" / "job.txt"
        code, _, err = call_cli(
            ["deuteron", "new", "--out", str(missing),
             "--no-default-targets"])
        self.assertEqual(code, 2)
        self.assertIn("cannot write", err)
        self.assertNotIn("Traceback", err)

    def test_new_defaults_query_with_fake(self):
        binary, args_log = make_fake(self.tmp)
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "0", "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        path = self.write_text("new_def0.job", out)
        values = job.read_job(path)
        self.assertEqual(values["stop_at"], "H0")
        self.assertEqual(values["pair_h0_a_fm"], "14.04720563349528")
        self.assertEqual(values["pair_h0_re_fm"], "2.2165")
        self.assertNotIn("pair_h0_range_fm", values)
        self.assertIn("defaults --force-set 0",
                      args_log.read_text())
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "2", "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        path = self.write_text("new_def2.job", out)
        values = job.read_job(path)
        self.assertEqual(values["pair_h0_singlet_a_fm"], "-23.739")
        self.assertEqual(values["pair_h0_singlet_re_fm"], "2.68")
        self.assertEqual(values["pair_h0_triplet_a_fm"], "5.42")
        self.assertEqual(values["pair_h0_triplet_re_fm"], "1.753")
        self.assertNotIn("pair_h0_a_fm", values)
        self.assertIn("defaults --force-set 2",
                      args_log.read_text())

    def test_new_no_default_targets_and_missing_binary(self):
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "2", "--no-default-targets"])
        self.assertEqual(code, 0, err)
        path = self.write_text("new_nodef.job", out)
        values = job.read_job(path)
        for key in ("pair_h0_a_fm", "pair_h0_singlet_a_fm",
                    "pair_h0_triplet_a_fm"):
            self.assertNotIn(key, values)
        missing = self.tmp / "missing_binary"
        code, _, err = call_cli(
            ["deuteron", "new", "--set", "0", "--binary", str(missing)])
        self.assertEqual(code, 2)
        self.assertIn("missing cgv2 binary", err)
        self.assertIn("--no-default-targets", err)

    def test_new_target_flags(self):
        missing = self.tmp / "missing_binary"
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "0", "--a",
             "6.424212294744347", "--re", "2.568893813594401",
             "--binary", str(missing)])
        self.assertEqual(code, 0, err)
        path = self.write_text("new_t0.job", out)
        values = job.read_job(path)
        self.assertEqual(values["pair_h0_a_fm"], "6.424212294744347")
        self.assertEqual(values["pair_h0_re_fm"], "2.568893813594401")
        code, out, err = call_cli(
            ["deuteron", "new", "--set", "2", "--singlet-a", "-18.9",
             "--singlet-re", "2.75", "--triplet-a", "5.42",
             "--triplet-re", "1.753", "--binary", str(missing)])
        self.assertEqual(code, 0, err)
        path = self.write_text("new_t2.job", out)
        values = job.read_job(path)
        self.assertEqual(values["pair_h0_singlet_a_fm"], "-18.9")
        self.assertEqual(values["pair_h0_triplet_re_fm"], "1.753")
        self.assertNotIn("pair_h0_a_fm", values)
        code, _, err = call_cli(
            ["deuteron", "new", "--set", "0", "--a", "abc"])
        self.assertEqual(code, 2)
        self.assertIn("target expects", err)

    def test_new_job_passes_discovery_probe_with_fake(self):
        binary, args_log = make_fake(self.tmp)
        out_path = self.tmp / "probe.job"
        code, _, err = call_cli(
            ["deuteron", "new", "--set", "1", "--stop-at", "W1", "--out",
             str(out_path)])
        self.assertEqual(code, 0, err)
        code, out, err = call_cli(
            ["describe", str(out_path), "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn("capability: ok", out)
        self.assertTrue(args_log.exists())


class TestA3(UIBase):
    def test_a3_new_defaults_and_sectors(self):
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--no-default-targets"])
        self.assertEqual(code, 0, err)
        self.assertIn("# gausscode_ui generated A=3 job", out)
        self.assertIn(
            "# template: examples/force-sets/set0/triton.job", out)
        values = job.read_job(self.write_text("a3_0.job", out))
        self.assertEqual(values["system"], "triton")
        self.assertEqual(values["inventory"],
                         "examples/force-sets/set0/set0.inv")
        self.assertEqual(values["basis"],
                         "examples/force-sets/bases/triton.txt")
        self.assertEqual(values["stop_at"], "H0")
        self.assertEqual(values["sector"], "L=0, S=1/2, J=1/2, T=1/2, parity=+")
        self.assertEqual(values["two_mt"], "-1")
        self.assertNotIn("pair_h0_a_fm", values)
        code, out, err = call_cli(
            ["a3", "new", "--set", "2", "--z", "2", "--s", "3/2",
             "--t", "3/2", "--no-default-targets"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_2.job", out))
        self.assertEqual(values["inventory"],
                         "examples/force-sets/set2/set2.inv")
        self.assertEqual(values["sector"], "L=0, S=3/2, J=3/2, T=3/2, parity=+")
        self.assertEqual(values["two_mt"], "1")
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--z", "1", "--s", "1/2",
             "--t", "3/2", "--no-default-targets"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_t32.job", out))
        self.assertEqual(values["sector"], "L=0, S=1/2, J=1/2, T=3/2, parity=+")
        self.assertEqual(values["two_mt"], "-1")
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--z", "0", "--l", "1",
             "--s", "1/2", "--no-default-targets"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_3n_l1.job", out))
        self.assertEqual(values["sector"], "L=1, S=1/2, J=3/2, T=3/2, parity=-")
        self.assertEqual(values["two_mt"], "-3")
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--z", "3", "--l", "2",
             "--s", "3/2", "--no-default-targets"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_3p_l2.job", out))
        self.assertEqual(values["sector"], "L=2, S=3/2, J=7/2, T=3/2, parity=+")
        self.assertEqual(values["two_mt"], "3")
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--z", "0", "--l", "1",
             "--s", "1/2", "--j", "1/2", "--t", "3/2",
             "--no-default-targets"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_3n_l1_j12.job", out))
        self.assertEqual(values["sector"], "L=1, S=1/2, J=1/2, T=3/2, parity=-")
        self.assertEqual(values["two_mt"], "-3")
        for args, fragment in (
                (["a3", "new", "--l", "3"], "L expects 0, 1 or 2"),
                (["a3", "new", "--l", "0.5"], "L expects 0, 1 or 2"),
                (["a3", "new", "--z", "4"], "Z expects 0"),
                (["a3", "new", "--z", "0", "--t", "1/2"],
                 "Z=0 (two_mt=-3) requires T=3/2"),
                (["a3", "new", "--j", "1/4"], "J expects 1/2"),
                (["a3", "new", "--l", "2", "--s", "1/2", "--j", "1/2"],
                 "J=1/2 is not allowed for L=2, S=1/2"),
                (["a3", "new", "--s", "1"], "S expects 1/2 or 3/2"),
                (["a3", "new", "--t", "2"], "T expects 1/2 or 3/2")):
            code, _, err = call_cli(args)
            self.assertEqual(code, 2, args)
            self.assertIn(fragment, err)

    def test_a3_new_defaults_query_and_explicit_targets(self):
        binary, args_log = make_fake(self.tmp)
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_def.job", out))
        self.assertEqual(values["pair_h0_a_fm"], "14.04720563349528")
        self.assertEqual(values["pair_h0_re_fm"], "2.2165")
        self.assertIn("defaults --force-set 0", args_log.read_text())
        missing = self.tmp / "missing_binary"
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--z", "2", "--a", "6.4",
             "--re", "2.5", "--binary", str(missing)])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_exp.job", out))
        self.assertEqual(values["pair_h0_a_fm"], "6.4")
        self.assertEqual(values["pair_h0_re_fm"], "2.5")
        self.assertEqual(values["two_mt"], "1")
        code, _, err = call_cli(
            ["a3", "new", "--set", "0", "--binary", str(missing)])
        self.assertEqual(code, 2)
        self.assertIn("missing cgv2 binary", err)
        self.assertIn("--no-default-targets", err)

    def test_a3_interactive_defaults_and_change(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "a3_int0"
        answers = [""] * 15 + [str(run_dir), "", "n"]
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, form=a3)
        self.assertEqual(code, 0)
        text = out.getvalue()
        self.assertIn("gausscode UI - A=3 triton/3He/3n/3p", text)
        for prompt in (
                "Z (protons) [1]: ",
                "L (orbital) [0]: ",
                "S (total spin) [1/2]: ",
                "J (total angular momentum) [1/2]: ",
                "T (isospin) [1/2]: ",
                "H0 3NF (kappa,strength) [no]: ",
                "H0 4NF (kappa,strength) [no]: "):
            self.assertIn(prompt, script.prompts)
        self.assertIn("stop level [H0]: ", script.prompts)
        self.assertNotIn("W1 3NF", " ".join(script.prompts))
        self.assertNotIn("W1 4NF", " ".join(script.prompts))
        self.assertIn("H0 a (fm) [14.04720563349528]: ", script.prompts)
        values = job.read_job(run_dir / "job.txt")
        self.assertEqual(values["system"], "triton")
        self.assertEqual(values["sector"], "L=0, S=1/2, J=1/2, T=1/2, parity=+")
        self.assertEqual(values["two_mt"], "-1")
        self.assertEqual(values["stop_at"], "H0")
        self.assertEqual(values["pair_h0_a_fm"], "14.04720563349528")
        self.assertEqual(values["no_h0_3nf"], "yes")
        self.assertEqual(values["no_h0_4nf"], "yes")
        self.assertNotIn("term_w1", values)
        self.assertNotIn("no_w1_3nf", values)
        run_dir2 = self.tmp / "a3_int1"
        answers = [""] * 15 + [str(run_dir2), "c", "z", "2", "y", "n"]
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, form=a3)
        self.assertEqual(code, 0)
        values = job.read_job(run_dir2 / "job.txt")
        self.assertEqual(values["two_mt"], "1")

    def test_a3_interactive_3n_l1_and_auto_adjust(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "a3_3n_int"
        answers = (
            [""] * 6 + ["0", "1", "", "3/2", ""] +
            [""] * 2 + [""] * 2 + [str(run_dir), "", "n"])
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, form=a3)
        self.assertEqual(code, 0)
        self.assertIn("T (isospin) [3/2]: ", script.prompts)
        values = job.read_job(run_dir / "job.txt")
        self.assertEqual(values["sector"], "L=1, S=1/2, J=3/2, T=3/2, parity=-")
        self.assertEqual(values["two_mt"], "-3")
        run_dir2 = self.tmp / "a3_l2_int"
        answers = [""] * 15 + [str(run_dir2), "c", "l", "2", "y", "n"]
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, form=a3)
        self.assertEqual(code, 0)
        values = job.read_job(run_dir2 / "job.txt")
        self.assertEqual(values["sector"], "L=2, S=1/2, J=5/2, T=1/2, parity=+")

    def test_a3_manybody_prompt_overrides(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "a3_mb"
        answers = (
            [""] * 4 + ["W1", ""] + [""] * 5 +
            ["2.5,-5.5", "no", "no", "1.5,2.0"] +
            [""] * 2 +
            [str(run_dir), "", "n"])
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, form=a3)
        self.assertEqual(code, 0)
        values = job.read_job(run_dir / "job.txt")
        self.assertEqual(values["term"], "3,2.5,-5.5")
        self.assertEqual(values["no_h0_4nf"], "yes")
        self.assertNotIn("no_h0_3nf", values)
        self.assertEqual(values["no_w1_3nf"], "yes")
        self.assertEqual(values["term_w1"], "4,1.5,2.0")
        self.assertNotIn("no_w1_4nf", values)

    def test_a3_new_manybody_flags(self):
        binary, _ = make_fake(self.tmp)
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--no-default-targets",
             "--binary", str(binary), "--h0-3nf", "2.5,-5.5",
             "--w1-3nf", "none"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_mb0.job", out))
        self.assertEqual(values["term"], "3,2.5,-5.5")
        self.assertEqual(values["no_h0_4nf"], "yes")
        self.assertNotIn("no_h0_3nf", values)
        self.assertEqual(values["no_w1_3nf"], "yes")
        self.assertNotIn("term_w1", values)
        code, out, err = call_cli(
            ["a3", "new", "--set", "0", "--no-default-targets",
             "--h0-3nf", "none"])
        self.assertEqual(code, 0, err)
        values = job.read_job(self.write_text("a3_mb1.job", out))
        self.assertEqual(values["no_h0_3nf"], "yes")
        self.assertNotIn("term", values)
        self.assertNotIn("no_h0_4nf", values)
        missing = self.tmp / "missing_binary"
        code, _, err = call_cli(
            ["a3", "new", "--set", "0", "--no-default-targets",
             "--binary", str(missing), "--w1-3nf", "2.5,-5.5"])
        self.assertEqual(code, 2)
        self.assertIn("native manybody query", err)
        code, _, err = call_cli(
            ["a3", "new", "--set", "0", "--no-default-targets",
             "--h0-3nf", "abc"])
        self.assertEqual(code, 2)
        self.assertIn("expects kappa_fm2,strength or no", err)

    def test_a3_base_job_manybody_overrides(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "a3_mb_base.job",
            "system = triton\n"
            "basis = examples/force-sets/toy-bases/triton.txt\n"
            "inventory = examples/force-sets/set0/set0.inv\n"
            "force_set = 0\nomega0 = 0.0\nlevels = 1\nstop_at = W1\n"
            "term = 3,2.5,-5.5\nno_w1_4nf = yes\n")
        script = ScriptedInput([""] * 17 + ["q"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, base_job=str(base),
                form=a3)
        self.assertEqual(code, 0)
        for prompt in (
                "H0 3NF (kappa,strength) [2.5,-5.5]: ",
                "H0 4NF (kappa,strength) [no]: ",
                "W1 3NF (kappa,strength) [2.0,-4.0]: ",
                "W1 4NF (kappa,strength) [no]: "):
            self.assertIn(prompt, script.prompts)

    def test_a3_interactive_base_job_and_system_check(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "a3_base.job",
            "system = triton\n"
            "basis = examples/force-sets/toy-bases/triton.txt\n"
            "inventory = examples/force-sets/set0/set0.inv\n"
            "force_set = 0\nomega0 = 0.0\nlevels = 1\n"
            "sector = 0,3,3,3,1\ntwo_mt = 1\n")
        script = ScriptedInput([""] * 15 + ["q"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, base_job=str(base),
                form=a3)
        self.assertEqual(code, 0)
        for prompt in (
                "Z (protons) [2]: ",
                "L (orbital) [0]: ",
                "S (total spin) [3/2]: ",
                "J (total angular momentum) [3/2]: ",
                "T (isospin) [3/2]: ",
                "H0 3NF (kappa,strength) [no]: "):
            self.assertIn(prompt, script.prompts)
        self.assertNotIn("W1 3NF", " ".join(script.prompts))
        code, _, err = call_cli(
            ["a3", "interactive", "--job", str(SET0_JOB), "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("a3 interactive edits triton jobs", err)

    def test_a3_base_job_3n_l1_sector(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "a3_3n_l1_base.job",
            "system = triton\n"
            "basis = build/basis/triton_l1.txt\n"
            "inventory = examples/force-sets/set0/set0.inv\n"
            "force_set = 0\nomega0 = 5.0\nlevels = 1\n"
            "sector = L=1, S=1/2, J=3/2, T=3/2, parity=-\ntwo_mt = -3\n")
        script = ScriptedInput([""] * 15 + ["q"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, base_job=str(base),
                form=a3)
        self.assertEqual(code, 0)
        for prompt in (
                "Z (protons) [0]: ",
                "L (orbital) [1]: ",
                "S (total spin) [1/2]: ",
                "J (total angular momentum) [3/2]: ",
                "T (isospin) [3/2]: "):
            self.assertIn(prompt, script.prompts)
        bad = self.write_text(
            "a3_bad_mt.job",
            "system = triton\n"
            "basis = examples/force-sets/toy-bases/triton.txt\n"
            "inventory = examples/force-sets/set0/set0.inv\n"
            "force_set = 0\nomega0 = 0.0\nlevels = 1\n"
            "sector = 0,1,1,1,1\ntwo_mt = -3\n")
        code, _, err = call_cli(
            ["a3", "interactive", "--job", str(bad), "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("job sector/two_mt inconsistent", err)
        bad_named = self.write_text(
            "a3_bad_named_sector.job",
            "system = triton\n"
            "basis = examples/force-sets/toy-bases/triton.txt\n"
            "inventory = examples/force-sets/set0/set0.inv\n"
            "force_set = 0\nomega0 = 0.0\nlevels = 1\n"
            "sector = L=0, S=1/2, J=1/2, T=1/2, parity=-\n"
            "two_mt = -1\n")
        code, _, err = call_cli(
            ["a3", "interactive", "--job", str(bad_named), "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("parity must be (-1)^L", err)

    def test_a3_state_set_change_and_defaults(self):
        state = a3.initial_state("0")
        changed = dataclasses.replace(
            state, set_number="2", inventory=a3.default_inventory("2"),
            base_values=a3.base_values("2"), z="2", s="3/2", j="3/2",
            t="1/2")
        values = a3.build_values(changed)
        self.assertEqual(values["inventory"],
                         "examples/force-sets/set2/set2.inv")
        self.assertEqual(values["sector"], "L=0, S=3/2, J=3/2, T=1/2, parity=+")
        self.assertEqual(values["two_mt"], "1")
        state_3n = dataclasses.replace(
            state, z="0", l="1", s="1/2", j="3/2", t="3/2")
        values = a3.build_values(state_3n)
        self.assertEqual(values["sector"], "L=1, S=1/2, J=3/2, T=3/2, parity=-")
        self.assertEqual(values["two_mt"], "-3")
        with self.assertRaises(ValueError):
            a3.build_values(dataclasses.replace(state, z="0", t="1/2"))

    def test_unified_interactive_system_prompt_default_deuteron(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "unified_def"
        script = ScriptedInput([""] * 9 + [str(run_dir), "", "n"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, prompt_system=True)
        self.assertEqual(code, 0)
        text = out.getvalue()
        self.assertEqual(script.prompts[0], "system [deuteron]: ")
        self.assertIn("gausscode UI - deuteron", text)
        self.assertNotIn("Z (protons)", " ".join(script.prompts))
        values = job.read_job(run_dir / "job.txt")
        self.assertEqual(values["system"], "deuteron")
        self.assertNotIn("sector", values)

    def test_unified_interactive_system_prompt_choose_a3(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "unified_a3"
        script = ScriptedInput(
            ["a3"] + [""] * 15 + [str(run_dir), "", "n"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, prompt_system=True)
        self.assertEqual(code, 0)
        text = out.getvalue()
        self.assertEqual(script.prompts[0], "system [deuteron]: ")
        self.assertIn("gausscode UI - A=3 triton/3He/3n/3p", text)
        self.assertIn("Z (protons) [1]: ", script.prompts)
        self.assertIn("T (isospin) [1/2]: ", script.prompts)
        self.assertNotIn("W1 3NF", " ".join(script.prompts))
        values = job.read_job(run_dir / "job.txt")
        self.assertEqual(values["system"], "triton")
        self.assertEqual(values["sector"], "L=0, S=1/2, J=1/2, T=1/2, parity=+")
        self.assertEqual(values["two_mt"], "-1")

    def test_unified_interactive_change_menu_and_base_job_system(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "unified_menu"
        script = ScriptedInput(
            [""] * 9 + [str(run_dir), "c", "system", "a3", "q"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, prompt_system=True)
        self.assertEqual(code, 0)
        text = out.getvalue()
        self.assertIn("Change which field?", text)
        self.assertIn("Z (protons)", text)
        base_run = self.tmp / "unified_triton_base"
        script = ScriptedInput([""] * 16 + [str(base_run), "", "n"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, prompt_system=True,
                base_job=str(ROOT / "examples/force-sets/set0/triton.job"))
        self.assertEqual(code, 0)
        self.assertEqual(script.prompts[0], "system [a3]: ")
        values = job.read_job(base_run / "job.txt")
        self.assertEqual(values["system"], "triton")

    def test_triton_job_discovery_and_run(self):
        binary, _ = make_fake(self.tmp)
        code, out, err = call_cli(
            ["describe", "examples/force-sets/set0/triton.job",
             "--no-probe", "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn("job: examples/force-sets/set0/triton.job", out)
        self.assertIn("system = triton", out)
        out_dir = self.tmp / "triton_run"
        code, out, err = call_cli(
            ["run", "examples/force-sets/set0/triton.job", "--out",
             str(out_dir), "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn("stop level: W2", out)
        self.assertIn("E0_MeV:", out)


class TestBasis(UIBase):
    def test_list_roles_hashes_and_all(self):
        native = self.tmp / "native"
        native.mkdir()
        native_file = native / "deuteron.txt"
        native_file.write_text("# fake basis\n")
        other_file = native / "custom.dat"
        other_file.write_text("# custom suffix basis\n")
        committed = ROOT / "examples/force-sets/toy-bases/deuteron.txt"
        committed_hash = deps.sha256_file(committed)
        realistic = ROOT / "examples/force-sets/bases/triton.txt"
        code, out, err = call_cli(["basis", "list", "--dir", str(native)])
        self.assertEqual(code, 0, err)
        self.assertIn(
            f"committed realistic    examples/force-sets/bases/triton.txt"
            f"  bytes={realistic.stat().st_size}  "
            f"sha256={deps.sha256_file(realistic)[:12]}...", out)
        self.assertIn(
            f"committed toy basis    examples/force-sets/toy-bases/deuteron.txt"
            f"  bytes={committed.stat().st_size}  "
            f"sha256={committed_hash[:12]}...", out)
        self.assertIn(
            f"native generated       {native_file}  "
            f"bytes={native_file.stat().st_size}  "
            f"sha256={deps.sha256_file(native_file)[:12]}...", out)
        self.assertIn(f"native generated       {other_file}", out)
        self.assertNotIn("# legacy generated", out)
        code, out, err = call_cli(
            ["basis", "list", "--dir", str(native), "--all", "--full-hash"])
        self.assertEqual(code, 0, err)
        self.assertIn("# legacy generated:", out)
        self.assertIn("# legacy generated (heavy):", out)
        self.assertIn(deps.sha256_file(native_file), out)
        code, out, err = call_cli(
            ["basis", "list", "--dir", str(native), "--no-hash"])
        self.assertEqual(code, 0, err)
        self.assertIn(f"bytes={native_file.stat().st_size}", out)
        self.assertNotIn("sha256=", out)
        code, out, err = call_cli(
            ["basis", "list", "--dir", str(self.tmp / "missing")])
        self.assertEqual(code, 0, err)
        self.assertIn(
            "(none; use `gausscode_ui.py basis create SYSTEM`)", out)

    def test_check_present_missing_and_binary(self):
        binary, _ = make_fake_basis(self.tmp)
        native = self.tmp / "native"
        code, out, err = call_cli(
            ["basis", "check", "deuteron", "--dir", str(native),
             "--binary", str(binary)])
        self.assertEqual(code, 2, err)
        self.assertIn("committed toy bases 5/5 ok", out)
        self.assertIn("committed realistic 2/2 ok", out)
        self.assertIn("[MISSING]", out)
        self.assertIn("hint: gausscode_ui.py basis create deuteron", out)
        native.mkdir()
        target = native / "deuteron.txt"
        target.write_text("# checked basis\n")
        code, out, err = call_cli(
            ["basis", "check", "deuteron", "--dir", str(native),
             "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn(f"basis {target} [ok]", out)
        self.assertIn(deps.sha256_file(target), out)
        code, out, err = call_cli(
            ["basis", "check", "--out", str(target), "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn(f"basis {target} [ok]", out)
        missing_file = self.tmp / "missing.txt"
        code, out, err = call_cli(
            ["basis", "check", "--out", str(missing_file),
             "--binary", str(binary)])
        self.assertEqual(code, 2, err)
        self.assertIn(f"basis {missing_file} [MISSING]", out)
        self.assertIn("basis create SYSTEM --out", out)
        code, _, err = call_cli(
            ["basis", "check", "deuteron", "--out", str(target),
             "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("takes SYSTEM or --out, not both", err)
        empty = self.tmp / "empty"
        code, out, err = call_cli(
            ["basis", "check", "--binary", str(binary), "--dir", str(empty)])
        self.assertEqual(code, 0, err)
        self.assertIn("native dir", out)
        self.assertIn("missing; use `gausscode_ui.py basis create SYSTEM`",
                      out)
        missing = self.tmp / "missing_binary"
        code, out, err = call_cli(
            ["basis", "check", "--binary", str(missing)])
        self.assertEqual(code, 2, err)
        self.assertIn(f"binary {missing} [MISSING]", out)
        self.assertIn("cmake --build build --target gausscode-cgv1", out)

    def test_create_refuses_existing_and_refresh_forwards_options(self):
        binary, args_log = make_fake_basis(self.tmp)
        native = self.tmp / "native"
        code, out, err = call_cli(
            ["basis", "create", "deuteron", "--dir", str(native),
             "--binary", str(binary), "--shapes", "5", "--seed", "7"])
        self.assertEqual(code, 0, err)
        target = native / "deuteron.txt"
        self.assertTrue(target.is_file())
        self.assertIn(f"created {target}", out)
        first_hash = deps.sha256_file(target)
        log = args_log.read_text()
        self.assertIn(
            f"basis deuteron --out {target} --shapes 5 --seed 7|cwd={ROOT}",
            log)
        code, _, err = call_cli(
            ["basis", "create", "deuteron", "--dir", str(native),
             "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("already exists", err)
        self.assertIn("basis refresh", err)
        self.assertEqual(first_hash, deps.sha256_file(target))
        code, out, err = call_cli(
            ["basis", "refresh", "deuteron", "--dir", str(native),
             "--binary", str(binary), "--shapes", "8"])
        self.assertEqual(code, 0, err)
        self.assertIn(f"refreshed {target}", out)
        self.assertIn(f"(previous sha256={first_hash[:12]}...)", out)
        self.assertNotEqual(first_hash, deps.sha256_file(target))
        new_target = self.tmp / "new_refresh.txt"
        code, out, err = call_cli(
            ["basis", "refresh", "deuteron", "--out", str(new_target),
             "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertIn(f"created {new_target}", out)
        self.assertNotIn("previous sha256", out)

    def test_create_out_path_parent_and_errors(self):
        binary, args_log = make_fake_basis(self.tmp)
        target = self.tmp / "sub" / "triton.txt"
        code, out, err = call_cli(
            ["basis", "create", "triton", "--out", str(target),
             "--binary", str(binary)])
        self.assertEqual(code, 0, err)
        self.assertTrue(target.is_file())
        self.assertIn(f"created {target}", out)
        self.assertIn(f"--out {target}", args_log.read_text())
        code, _, err = call_cli(
            ["basis", "create", "triton", "--out", str(target),
             "--dir", str(self.tmp), "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("takes --out or --dir, not both", err)
        missing = self.tmp / "missing_binary"
        code, _, err = call_cli(
            ["basis", "create", "deuteron", "--out",
             str(self.tmp / "x.txt"), "--binary", str(missing)])
        self.assertEqual(code, 2)
        self.assertIn("missing gausscode binary", err)
        self.assertIn("cmake --build build --target gausscode-cgv1", err)
        fail_dir = self.tmp / "fail"
        fail_dir.mkdir()
        failing, _ = make_fake_basis(fail_dir, exit_code=2)
        code, _, err = call_cli(
            ["basis", "create", "deuteron", "--out",
             str(self.tmp / "f.txt"), "--binary", str(failing)])
        self.assertEqual(code, 2)
        self.assertIn("gausscode basis deuteron failed (exit 2)", err)
        self.assertIn("fake basis failure", err)
        l1_target = self.tmp / "triton_l1.txt"
        code, out, err = call_cli(
            ["basis", "create", "triton", "--out", str(l1_target),
             "--binary", str(binary), "--kind", "spin-local",
             "--family", "trial", "--shapes", "4", "--orbital-l", "1",
             "--sector", "1,1,1,1,-1"])
        self.assertEqual(code, 0, err)
        self.assertIn("--orbital-l 1 --sector 1,1,1,1,-1",
                      args_log.read_text())

    def test_import_forwards_native_import_options(self):
        binary, args_log = make_fake_basis(self.tmp)
        target = self.tmp / "triton_import.txt"
        widths = self.tmp / "widths.txt"
        directions = self.tmp / "directions.txt"
        widths.write_text("1.0 0.0 0.0 1.0\n")
        directions.write_text("1.0 0.0\n")
        code, out, err = call_cli(
            ["basis", "import", "triton", "--out", str(target),
             "--binary", str(binary), "--widths", str(widths),
             "--directions", str(directions),
             "--sector", "1,1,1,1,-1"])
        self.assertEqual(code, 0, err)
        self.assertIn(f"created {target}", out)
        self.assertTrue(target.is_file())
        self.assertIn(
            f"basis import triton --out {target} --widths {widths} "
            f"--directions {directions} --sector 1,1,1,1,-1|cwd={ROOT}",
            args_log.read_text())
        code, _, err = call_cli(
            ["basis", "import", "triton", "--out", str(target),
             "--binary", str(binary), "--widths", str(widths)])
        self.assertEqual(code, 2)
        self.assertIn("already exists", err)
        self.assertIn("choose a new --out", err)
        code, _, err = call_cli(
            ["basis", "import", "triton", "--out", str(self.tmp / "x.txt"),
             "--dir", str(self.tmp), "--binary", str(binary),
             "--widths", str(widths)])
        self.assertEqual(code, 2)
        self.assertIn("takes --out or --dir, not both", err)
        fail_dir = self.tmp / "fail_import"
        fail_dir.mkdir()
        failing, _ = make_fake_basis(fail_dir, exit_code=2)
        code, _, err = call_cli(
            ["basis", "import", "triton", "--out",
             str(self.tmp / "f.txt"), "--binary", str(failing),
             "--widths", str(widths)])
        self.assertEqual(code, 2)
        self.assertIn("gausscode basis import triton failed (exit 2)", err)

    def test_basis_usage_errors(self):
        code, _, err = call_cli(["basis"])
        self.assertEqual(code, 2)
        self.assertIn("ACTION", err)
        code, _, err = call_cli(["basis", "list", "--bogus"])
        self.assertEqual(code, 2)
        self.assertIn("unrecognized arguments", err)
        code, _, err = call_cli(["--bogus"])
        self.assertEqual(code, 2)
        self.assertIn("unrecognized arguments", err)


class TestSummaryAndRender(UIBase):
    def test_force_set_summary_layout_and_verbatim_values(self):
        csv_path = self.write_text("force.csv", FORCE_SET_CSV)
        text = render.summary_text(csv_path, {"stop_at": "W1"}, "cgv2")
        expected = (
            "stop level: W1\n"
            "\n"
            "channel: 1S0\n"
            "E0_MeV: -1.7320140142485791\n"
            "E1_MeV: -4.81016373379207\n"
            "E2_MeV: -1.6795240695036349\n"
            "E_cumulative_MeV: -8.221701817544284\n"
            "r_m_fm: 1.9771003077897762\n"
            "Δr_m_fm: -0.6981636559612908\n"
            "r_p_fm: 1.9771003077897762\n"
            "r_ch_fm: 2.129191998805561\n"
            "Δr_ch_fm: -0.6482926762185137\n"
            "pair_H0: g_s = g_t = -17.0 MeV, R = 2.0 fm\n"
            "pair_W1: g_s = -12.0 MeV, g_t = -6.0 MeV, R = 1.7 fm\n"
            "\n"
            "channel: 3S1\n"
            "E0_MeV: -1.7320140142485791\n"
            "E1_MeV: -2.463045905082972\n"
            "E2_MeV: -0.45606012910340715\n"
            "E_cumulative_MeV: -4.651120048434958\n"
            "r_m_fm: 1.9771003077897762\n"
            "Δr_m_fm: -0.35193865224824405\n"
            "r_p_fm: 1.9771003077897762\n"
            "r_ch_fm: 2.129191998805561\n"
            "Δr_ch_fm: -0.3274713331514744\n"
            "pair_H0: g_s = g_t = -17.0 MeV, R = 2.0 fm\n"
            "pair_W1: g_s = -12.0 MeV, g_t = -6.0 MeV, R = 1.7 fm\n"
        )
        self.assertEqual(text, expected)

    def test_dense_summary_layout(self):
        csv_path = self.write_text("dense.csv", DENSE_CSV)
        text = render.summary_text(csv_path, {}, "cgv1")
        expected = (
            "channel: 1S0\n"
            "h0_MeV: 0.0\n"
            "E_MeV: -2.224\n"
            "r_m_fm: 1.977\n"
            "r_ch_fm: 2.129\n"
            "force: separable\n"
            "R_fm: 1.77\n"
            "g_MeV: -16.96\n"
            "\n"
            "channel: 3S1\n"
            "h0_MeV: 0.0\n"
            "E_MeV: -2.224\n"
            "r_m_fm: 1.977\n"
            "r_ch_fm: 2.129\n"
            "force: separable\n"
            "R_fm: 1.77\n"
            "g_MeV: -16.96\n"
        )
        self.assertEqual(text, expected)

    def test_pair_formatting_common_singlet_triplet_and_fallback(self):
        csv_text = (
            "channel,e0_mev,e1_mev,e2_mev,cumulative_mev,matter_radius_fm,"
            "charge_radius_fm,pair_h0,pair_w1\n"
            "1S0,-3.394,-7.058,-2.357,-12.809,1.786,1.953,"
            "\"singlet:-20.0,triplet:-11.0,range:2.0\","
            "\"singlet:-15.0,triplet:-7.0,range:1.7\"\n"
        )
        csv_path = self.write_text("set2.csv", csv_text)
        text = render.summary_text(csv_path, {"stop_at": "W2"}, "cgv2")
        self.assertIn(
            "pair_H0: g_s = -20.0 MeV, g_t = -11.0 MeV, R = 2.0 fm\n", text)
        self.assertIn(
            "pair_W1: g_s = -15.0 MeV, g_t = -7.0 MeV, R = 1.7 fm\n", text)
        self.assertEqual(render._format_pair_value("mystery"), "mystery")
        self.assertEqual(
            render._format_pair_value(
                "singlet:-14.0,triplet:-35.5,range_s:1.635,range_t:1.291"),
            "g_s = -14.0 MeV, R_s = 1.635 fm; "
            "g_t = -35.5 MeV, R_t = 1.291 fm")

    def test_summary_observables_common_and_set2_record_tokens(self):
        csv_path = self.write_text("force.csv", FORCE_SET_CSV)
        common = (
            "record: mode=cgv2 "
            "pair_observables=h0:common:a=6.424212294744346,"
            "re=2.5688938135944013 status=ok\n")
        text = render.summary_text(csv_path, {"stop_at": "W2"}, "cgv2",
                                   record_text=common)
        line = ("H0 a/r_e: a = 6.424212294744346 fm, "
                "r_e = 2.5688938135944013 fm\n")
        self.assertEqual(text.count(line), 2)
        self.assertEqual(
            render._format_observables(
                "h0:singlet:a=-18.9,re=2.75;triplet:a=5.42,re=1.753"),
            "1S0 a = -18.9 fm, r_e = 2.75 fm; "
            "3S1 a = 5.42 fm, r_e = 1.753 fm")
        self.assertEqual(render._format_observables("mystery"), "")
        self.assertEqual(render._record_field("", "pair_observables"), "")
        # Without the record token no observables line is emitted.
        plain = render.summary_text(csv_path, {"stop_at": "W2"}, "cgv2")
        self.assertNotIn("H0 a/r_e:", plain)

    def test_format_run_result_relative_and_absolute(self):
        def make_result(directory):
            return run.RunResult(
                ok=True, directory=directory,
                job_path=ROOT / "examples/force-sets/set0/deuteron.job",
                manifest_path=directory / "manifest.txt",
                log_path=directory / "run.log",
                csv_path=directory / "out.csv",
                record_path=directory / "out.rec",
                command=[], returncode=0, summary="stop_at: W2\n")
        repo_dir = ROOT / "runs" / "set0-deuteron-x"
        text = render.format_run_result(make_result(repo_dir))
        self.assertIn("saved: runs/set0-deuteron-x", text)
        self.assertIn("job       examples/force-sets/set0/deuteron.job", text)
        self.assertIn("manifest  runs/set0-deuteron-x/manifest.txt", text)
        self.assertIn("csv       runs/set0-deuteron-x/out.csv", text)
        temp_dir = self.tmp / "out"
        text = render.format_run_result(make_result(temp_dir))
        self.assertIn(f"saved: {temp_dir}", text)
        self.assertIn(f"csv       {temp_dir / 'out.csv'}", text)

    def test_generated_header_is_comments_only(self):
        values = deuteron.new_values("0")
        plan = deps.build_plan(values, None, "generated job", probe=False)
        header = render.dependency_header(
            plan, template="examples/force-sets/set0/deuteron.job")
        self.assertTrue(all(line.startswith("#")
                            for line in header.splitlines()))
        text = header + deuteron.job_body(values)
        path = self.write_text("parsed.job", text)
        parsed = job.read_job(path)
        self.assertEqual(parsed, values)

    def test_set_rewrites_inventory_but_manual_inventory_does_not(self):
        state = deuteron.initial_state("0")
        changed = dataclasses.replace(
            state, set_number="1",
            inventory=deuteron.default_inventory("1"))
        values = deuteron.build_values(changed)
        self.assertEqual(values["force_set"], "1")
        self.assertEqual(values["inventory"],
                         "examples/force-sets/set1/deuteron.inv")
        custom = dataclasses.replace(state, inventory="custom/my.inv")
        values = deuteron.build_values(custom)
        self.assertEqual(values["force_set"], "0")
        self.assertEqual(values["inventory"], "custom/my.inv")

    def test_build_values_preserves_base_keys_and_drops_outputs(self):
        state = deuteron.initial_state("1")
        base = dict(state.base_values)
        base["nn_table_w1"] = "examples/force-sets/set1/nn_w1.txt"
        base["csv"] = "ignored.csv"
        base["record"] = "ignored.rec"
        state = dataclasses.replace(state, base_values=base)
        values = deuteron.build_values(state)
        self.assertEqual(values["nn_table_w1"],
                         "examples/force-sets/set1/nn_w1.txt")
        self.assertNotIn("csv", values)
        self.assertNotIn("record", values)


class TestInteractive(UIBase):
    def run_session(self, answers, binary, **kwargs):
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script, **kwargs)
        return code, out.getvalue(), script

    def test_defaults_review_and_run(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int0"
        answers = [""] * 8 + [str(run_dir), "", "n"]
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("gausscode UI - deuteron", out)
        self.assertIn("Review", out)
        self.assertIn("probe               exit 0", out)
        self.assertIn("capability: ok", out)
        self.assertIn("saved:", out)
        self.assertIn("1S0", out)
        self.assertTrue((run_dir / "job.txt").is_file())
        self.assertTrue((run_dir / "out.csv").is_file())
        self.assertIn("trap (ħω0, MeV) [0.5]: ", script.prompts)
        self.assertIn("stop level [H0]: ", script.prompts)
        self.assertIn(
            "basis [examples/force-sets/bases/deuteron.txt]: ",
            script.prompts)
        self.assertIn("overlap tolerance [1e-08]: ", script.prompts)
        self.assertIn("H0 a (fm) [14.04720563349528]: ",
                      script.prompts)
        self.assertIn("H0 r_e (fm) [2.2165]: ", script.prompts)
        self.assertNotIn("H0 R (fm)", " ".join(script.prompts))
        self.assertNotIn("H0 R (fm)", out)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("# gausscode_ui generated deuteron job", job_txt)
        self.assertIn("stop_at = H0", job_txt)
        self.assertIn("pair_h0_a_fm = 14.04720563349528", job_txt)
        self.assertIn("pair_h0_re_fm = 2.2165", job_txt)

    def test_set2_defaults_prefilled_and_set_change_requery(self):
        binary, args_log = make_fake(self.tmp)
        run_dir = self.tmp / "int_set2"
        answers = (["2"] + [""] * 9 + [str(run_dir), "", "n"])
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("H0 1S0 a (fm) [-23.739]: ", script.prompts)
        self.assertIn("H0 1S0 r_e (fm) [2.68]: ", script.prompts)
        self.assertIn("H0 3S1 a (fm) [5.42]: ", script.prompts)
        self.assertIn("H0 3S1 r_e (fm) [1.753]: ", script.prompts)
        self.assertNotIn("H0 a (fm)", " ".join(script.prompts))
        self.assertNotIn("H0 1S0 R (fm)", " ".join(script.prompts))
        self.assertNotIn("H0 3S1 R (fm)", " ".join(script.prompts))
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("pair_h0_singlet_a_fm = -23.739", job_txt)
        self.assertIn("pair_h0_triplet_re_fm = 1.753", job_txt)
        self.assertNotIn("pair_h0_a_fm", job_txt)
        log = args_log.read_text()
        self.assertIn("defaults --force-set 0", log)
        self.assertIn("defaults --force-set 2", log)

    def test_none_clears_prefilled_targets_to_inventory_strengths(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_clear"
        answers = ([""] * 6 + ["none", "none"] +
                   [str(run_dir), "", "n"])
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertNotIn("H0 R (fm)", " ".join(script.prompts))
        job_txt = (run_dir / "job.txt").read_text()
        self.assertNotIn("pair_h0_", job_txt)

    def test_fixture_overlap_tolerance_display_and_basis_edit(self):
        fixture = ROOT / "examples/force-sets/toy-bases/deuteron.txt"
        self.assertEqual(deps.fixture_overlap_tolerance(fixture), "1e-8")
        custom = self.tmp / "custom_fx.txt"
        custom.write_text(fixture.read_text().replace(
            "overlap_tolerance 1e-8", "overlap_tolerance 2.5e-9"))
        self.assertEqual(deps.fixture_overlap_tolerance(custom), "2.5e-9")
        self.assertEqual(
            deps.fixture_overlap_tolerance(self.tmp / "missing.txt"), "1e-8")
        no_line = self.tmp / "noline.txt"
        no_line.write_text("system deuteron\n")
        self.assertEqual(deps.fixture_overlap_tolerance(no_line), "1e-8")
        state = deuteron.initial_state("0")
        self.assertEqual(state.overlap_default, "1e-08")
        self.assertEqual(
            state.basis, "examples/force-sets/bases/deuteron.txt")
        edited = interactive._prompt_field(
            state, "basis", "basis", "text", "",
            lambda prompt="": str(custom), None, deuteron)
        self.assertEqual(edited.overlap_default, "2.5e-9")
        job_path = self.write_text(
            "custom_basis.job", self.deuteron_job_text(basis=str(custom)))
        binary, _ = make_fake(self.tmp)
        script = ScriptedInput([""] * 9 + ["q"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                base_job=str(job_path), binary=str(binary),
                input_func=script)
        self.assertEqual(code, 0)
        self.assertIn("overlap tolerance [2.5e-9]: ", script.prompts)

    def test_again_refreshes_run_dir_and_avoids_collision(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_again"
        answers = [""] * 8 + [
            str(run_dir), "", "y", "q"]
        script = ScriptedInput(answers)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = interactive.run_interactive(
                binary=str(binary), input_func=script)
        self.assertEqual(code, 0)
        self.assertEqual(out.getvalue().count("saved:"), 1)
        run_lines = [line for line in out.getvalue().splitlines()
                     if "run directory =" in line]
        self.assertTrue(run_lines)
        self.assertIn("runs/set0-deuteron-", run_lines[-1])
        self.assertIn("Change which field?", out.getvalue())
        base = self.tmp / "existing_run"
        base.mkdir()
        state = deuteron.initial_state("0")
        with mock.patch.object(
                deuteron, "default_run_dir", return_value=str(base)):
            self.assertEqual(
                interactive._fresh_run_dir(state, deuteron),
                f"{base}-2")
        previous = self.tmp / "previous_run"
        state = dataclasses.replace(state, run_dir=str(previous))
        with mock.patch.object(
                deuteron, "default_run_dir", return_value=str(previous)):
            self.assertEqual(
                interactive._fresh_run_dir(state, deuteron),
                f"{previous}-2")
        self.assertIn("set2-triton-", a3.default_run_dir("2"))

    def test_base_job_targets_stay_explicit(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "base_targets.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set0/deuteron.inv\n"
            "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n"
            "pair_h0_a_fm = 6.424212294744347\n"
            "pair_h0_range_fm = 2.0\n")
        run_dir = self.tmp / "int_base_targets"
        answers = [""] * 9 + [str(run_dir), "", "n"]
        code, out, script = self.run_session(
            answers, binary, base_job=str(base))
        self.assertEqual(code, 0)
        self.assertIn("H0 a (fm) [6.424212294744347]: ", script.prompts)
        self.assertIn("H0 r_e (fm) [(unset)]: ", script.prompts)
        self.assertIn("H0 R (fm) [2.0]: ", script.prompts)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("pair_h0_a_fm = 6.424212294744347", job_txt)
        self.assertIn("pair_h0_range_fm = 2.0", job_txt)
        self.assertNotIn("pair_h0_re_fm", job_txt)
        self.assertIn("H0 R (fm)", out)

    def test_conditional_range_prompt_common(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_range_common"
        answers = ([
            "", "", "", "", "", "",
            "", "none", "2.0",
            str(run_dir), "", "n",
        ])
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("H0 r_e (fm) [2.2165]: ", script.prompts)
        self.assertIn("H0 R (fm) [(unset)]: ", script.prompts)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("pair_h0_a_fm = 14.04720563349528", job_txt)
        self.assertIn("pair_h0_range_fm = 2.0", job_txt)
        self.assertNotIn("pair_h0_re_fm", job_txt)

    def test_conditional_range_prompt_after_clearing_a(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_range_clear_a"
        answers = (
            [""] * 6 + ["none", "", "2.0"] +
            [str(run_dir), "", "n"]
        )
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("H0 a (fm) [14.04720563349528]: ", script.prompts)
        self.assertIn("H0 r_e (fm) [2.2165]: ", script.prompts)
        self.assertIn("H0 R (fm) [(unset)]: ", script.prompts)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertNotIn("pair_h0_a_fm", job_txt)
        self.assertIn("pair_h0_re_fm = 2.2165", job_txt)
        self.assertIn("pair_h0_range_fm = 2.0", job_txt)

    def test_change_menu_shows_active_range(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "base_range.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set0/deuteron.inv\n"
            "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n"
            "pair_h0_a_fm = 6.424212294744347\n"
            "pair_h0_range_fm = 2.0\n")
        run_dir = self.tmp / "int_menu_range"
        answers = [""] * 9 + [str(run_dir), "c", "q"]
        code, out, _ = self.run_session(
            answers, binary, base_job=str(base))
        self.assertEqual(code, 0)
        self.assertIn("Change which field?", out)
        self.assertIn("H0 R (fm) = 2.0", out)

    def test_set2_conditional_range_prompt_per_channel(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_range_set2"
        answers = (
            ["2"] + [""] * 5 +
            ["", "none", "2.0", "", ""] +
            [str(run_dir), "", "n"]
        )
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("H0 1S0 R (fm) [(unset)]: ", script.prompts)
        self.assertNotIn("H0 3S1 R (fm)", " ".join(script.prompts))
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("pair_h0_singlet_a_fm = -23.739", job_txt)
        self.assertIn("pair_h0_singlet_range_fm = 2.0", job_txt)
        self.assertNotIn("pair_h0_singlet_re_fm", job_txt)
        self.assertIn("pair_h0_triplet_a_fm = 5.42", job_txt)
        self.assertIn("pair_h0_triplet_re_fm = 1.753", job_txt)
        self.assertNotIn("pair_h0_triplet_range_fm", job_txt)

    def test_change_menu_hides_inactive_range(self):
        binary, _ = make_fake(self.tmp)
        answers = [""] * 8 + ["", "c", "q"]
        code, out, _ = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("Change which field?", out)
        self.assertNotIn("H0 R (fm)", out)

    def test_change_field_loop_and_again(self):
        binary, _ = make_fake(self.tmp)
        run1 = self.tmp / "int1"
        run2 = self.tmp / "int2"
        answers = [
            "", "", "", "", "", "", "", "", str(run1),
            "y",
            "y", "9", str(run2),
            "c", "4", "2.0",
            "y", "n",
        ]
        code, out, _ = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("Change which field?", out)
        self.assertIn("omega0 = 0.5", (run1 / "job.txt").read_text())
        self.assertIn("omega0 = 2.0", (run2 / "job.txt").read_text())
        self.assertEqual(out.count("saved:"), 2)

    def test_set_rewrites_inventory_prompt(self):
        binary, _ = make_fake(self.tmp)
        answers = ["1"] + [""] * 8 + ["q"]
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn(
            "inventory [examples/force-sets/set1/deuteron.inv]: ",
            script.prompts)
        self.assertIn("examples/force-sets/set1/deuteron.inv", out)

    def test_invalid_value_help_and_eof(self):
        binary, _ = make_fake(self.tmp)
        answers = ["9", "?", ""]
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("set expects 0, 1 or 2", out)
        self.assertIn("Force set 0|1|2", out)
        self.assertIn("force set [0]: ", script.prompts)

    def test_probe_failure_returns_to_change_menu(self):
        binary, _ = make_fake(
            self.tmp, probe_text="capability: broken\n", probe_exit=2)
        run_dir = self.tmp / "int3"
        answers = [
            "", "", "", "", "", "", "", "", str(run_dir),
            "4", "2.0",
            "q",
        ]
        code, out, _ = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("preflight failed; change a field or quit.", out)
        self.assertIn("capability: broken", out)
        self.assertIn("Change which field?", out)
        self.assertFalse(run_dir.exists())

    def test_run_prompt_invalid_input_does_not_reprobe(self):
        binary, args_log = make_fake(self.tmp)
        run_dir = self.tmp / "int5"
        answers = [
            "", "", "", "", "", "", "", "", str(run_dir),
            "zzz", "?", "y", "n",
        ]
        code, out, _ = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertEqual(out.count("Review"), 1)
        self.assertEqual(out.count("capability: ok"), 1)
        probe_calls = [line for line in args_log.read_text().splitlines()
                       if "--check" in line]
        self.assertEqual(len(probe_calls), 1)
        self.assertEqual(out.count("enter y, n, c or q"), 1)
        self.assertTrue((run_dir / "out.csv").is_file())

    def test_base_job_preserves_extra_keys(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "base_extra.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set1/deuteron.inv\n"
            "force_set = 1\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n"
            "nn_table_w1 = examples/force-sets/set1/nn_w1.txt\n"
            "csv = ignored.csv\n")
        run_dir = self.tmp / "int6"
        answers = ["", "", "", "", "", "", "", "", str(run_dir), "y", "n"]
        code, out, _ = self.run_session(answers, binary, base_job=str(base))
        self.assertEqual(code, 0)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("nn_table_w1 = examples/force-sets/set1/nn_w1.txt",
                      job_txt)
        self.assertNotIn("csv =", job_txt)

    def test_set_change_resets_base_and_drops_stale_keys(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "base_set1.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set1/deuteron.inv\n"
            "force_set = 1\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n"
            "nn_table_w1 = examples/force-sets/set1/nn_w1.txt\n")
        run_dir = self.tmp / "int7"
        answers = [
            "0", "", "", "", "", "", "", "", str(run_dir), "y", "n",
        ]
        code, out, _ = self.run_session(answers, binary, base_job=str(base))
        self.assertEqual(code, 0)
        self.assertIn("probe               exit 0", out)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertNotIn("nn_table_w1", job_txt)
        self.assertIn("force_set = 0", job_txt)
        self.assertIn("inventory = examples/force-sets/set0/deuteron.inv",
                      job_txt)

    def test_base_job_custom_inventory_kept_when_set_unchanged(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "custom_inv.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set2/deuteron.inv\n"
            "force_set = 1\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n")
        run_dir = self.tmp / "int8"
        answers = ["", "", "", "", "", "", "", "", str(run_dir), "y", "n"]
        code, _, _ = self.run_session(answers, binary, base_job=str(base))
        self.assertEqual(code, 0)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("inventory = examples/force-sets/set2/deuteron.inv",
                      job_txt)

    def test_run_dir_display_relative_for_default_and_review_problem(self):
        binary, _ = make_fake(self.tmp)
        code, out, script = self.run_session(
            [""] * 9 + ["q"], binary)
        self.assertEqual(code, 0)
        self.assertIn("run directory       runs/set0-deuteron-", out)
        self.assertTrue(any(prompt.startswith(
            "run directory [runs/set0-deuteron-") for prompt in script.prompts))
        missing = self.write_text(
            "missing_base.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/missing.txt\n"
            "inventory = examples/force-sets/set0/deuteron.inv\n"
            "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n")
        run_dir = self.tmp / "int9"
        answers = ["", "", "", "", "", "", "", "", str(run_dir), "q"]
        code, out, _ = self.run_session(answers, binary,
                                        base_job=str(missing))
        self.assertEqual(code, 0)
        self.assertIn(
            "problem             missing basis fixture: "
            "examples/force-sets/toy-bases/missing.txt", out)
        self.assertIn("preflight failed; change a field or quit.", out)

    def test_interactive_common_target_fields(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_t0"
        answers = [
            "", "", "", "", "", "",
            "6.424212294744347", "2.568893813594401",
            str(run_dir), "y", "n",
        ]
        code, out, script = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        self.assertIn("H0 a (fm) [14.04720563349528]: ", script.prompts)
        self.assertIn("H0 r_e (fm) [2.2165]: ", script.prompts)
        self.assertNotIn("H0 R (fm)", " ".join(script.prompts))
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("pair_h0_a_fm = 6.424212294744347", job_txt)
        self.assertIn("pair_h0_re_fm = 2.568893813594401", job_txt)
        self.assertNotIn("pair_h0_range_fm", job_txt)
        self.assertNotIn("pair_h0_singlet_a_fm", job_txt)

    def test_interactive_set2_channel_target_fields(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_t2"
        answers = [
            "", "", "", "", "", "",
            "-18.9", "2.75", "5.42", "1.753",
            str(run_dir), "y", "n",
        ]
        code, out, script = self.run_session(
            answers, binary, base_job=str(SET2_JOB))
        self.assertEqual(code, 0)
        self.assertIn("H0 1S0 a (fm) [-23.739]: ", script.prompts)
        self.assertIn("H0 3S1 r_e (fm) [1.753]: ", script.prompts)
        self.assertNotIn("H0 1S0 R (fm)", " ".join(script.prompts))
        self.assertNotIn("H0 3S1 R (fm)", " ".join(script.prompts))
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("pair_h0_singlet_a_fm = -18.9", job_txt)
        self.assertIn("pair_h0_singlet_re_fm = 2.75", job_txt)
        self.assertIn("pair_h0_triplet_a_fm = 5.42", job_txt)
        self.assertIn("pair_h0_triplet_re_fm = 1.753", job_txt)
        self.assertNotIn("pair_h0_a_fm", job_txt)

    def test_set_change_clears_targets(self):
        binary, _ = make_fake(self.tmp)
        run_dir = self.tmp / "int_tc"
        answers = [
            "", "", "", "", "", "",
            "1.0", "2.0",
            str(run_dir),
            "c", "1", "1",
            "y", "n",
        ]
        code, out, _ = self.run_session(answers, binary)
        self.assertEqual(code, 0)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertNotIn("pair_h0_a_fm = 1.0", job_txt)
        self.assertNotIn("pair_h0_re_fm = 2.0", job_txt)
        self.assertIn("pair_h0_a_fm = 14.04720563349528", job_txt)
        self.assertIn("pair_h0_re_fm = 2.2165", job_txt)
        self.assertIn("force_set = 1", job_txt)

    def test_base_job_dense_and_state_rejected(self):
        binary, _ = make_fake(self.tmp)
        dense = self.write_text(
            "dense_base.job",
            "system = deuteron\n"
            "basis = build/fixtures/deuteron_separable.txt\n"
            "omega0 = 0.0\nlevels = 1\n")
        code, _, err = call_cli(
            ["interactive", "--job", str(dense), "--binary", str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("force-set deuteron jobs", err)
        state_base = self.write_text(
            "state_base.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set0/deuteron.inv\n"
            "force_set = 0\nomega0 = 0.5\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n"
            "state = state.txt\n")
        code, _, err = call_cli(
            ["interactive", "--job", str(state_base), "--binary",
             str(binary)])
        self.assertEqual(code, 2)
        self.assertIn("job key 'state' is not supported", err)

    def test_missing_binary_exit_2(self):
        missing = self.tmp / "missing"
        code, _, err = call_cli(
            ["interactive", "--binary", str(missing)])
        self.assertEqual(code, 2)
        self.assertIn("missing cgv2 binary", err)
        self.assertIn("cmake --build build --target gausscode-cgv2", err)

    def test_review_and_missing_binary_use_relative_paths(self):
        original = deps.ROOT
        build_dir = self.tmp / "build" / "cgv2"
        build_dir.mkdir(parents=True)
        binary, _ = make_fake(build_dir)
        run_dir = self.tmp / "int10"
        answers = ["", "", "", "", "", "", "", "", "", str(run_dir), "q"]
        try:
            deps.ROOT = self.tmp
            code, out, _ = self.run_session(answers, binary)
            self.assertEqual(code, 0)
            self.assertIn(
                "  binary              build/cgv2/fake_gausscode [ok]", out)
            missing = build_dir / "missing_binary"
            code, _, err = call_cli(
                ["interactive", "--binary", str(missing)])
            self.assertEqual(code, 2)
            self.assertIn("missing cgv2 binary: build/cgv2/missing_binary",
                          err)
        finally:
            deps.ROOT = original

    def test_base_job_editing(self):
        binary, _ = make_fake(self.tmp)
        base = self.write_text(
            "base.job",
            "system = deuteron\n"
            "basis = examples/force-sets/toy-bases/deuteron.txt\n"
            "inventory = examples/force-sets/set1/deuteron.inv\n"
            "force_set = 1\nomega0 = 2.0\nlevels = 1\n"
            "no_w1_3nf = yes\nno_w1_4nf = yes\n")
        run_dir = self.tmp / "int4"
        answers = ["", "", "", "", "", "", "", "", str(run_dir), "", "n"]
        code, out, _ = self.run_session(answers, binary, base_job=str(base))
        self.assertEqual(code, 0)
        self.assertIn("Review", out)
        job_txt = (run_dir / "job.txt").read_text()
        self.assertIn("force_set = 1", job_txt)
        self.assertIn("omega0 = 2.0", job_txt)


if __name__ == "__main__":
    unittest.main(verbosity=2)
