"""Job files (jobfile.py) and the `fewbody_cg job` command (fdv2 conventions)."""
import io
from contextlib import redirect_stderr
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from fewbody_cg.jobfile import JobFile, parse_num_list, phys_const_from_job
from fewbody_cg.physconst import DEFAULT_PHYS_CONST

ROOT = Path(__file__).resolve().parents[1]


def run_cli(*args, stdin=None):
    return subprocess.run([sys.executable, "-m", "fewbody_cg", *args],
                          cwd=ROOT, capture_output=True, text=True, input=stdin)


class JobFileChecks(unittest.TestCase):
    def test_parse_vectors(self):
        text = ("# leading comment\n"
                "\n"
                "system = triton   # trailing comment\n"
                "levels = 2\n"
                "levels = 3\n"
                "not a key value line\n"
                "empty =\n"
                "= value\n"
                "joined = 1.5 &\n"
                "  2.5\n"
                "flag_on = yes\n"
                "flag_off = off\n"
                "unknown_key = kept\n")
        job = JobFile()
        err = io.StringIO()
        with redirect_stderr(err):
            job.load_stream(io.StringIO(text), "test")
        self.assertEqual(job.get("system", ""), "triton")
        self.assertEqual(job.get_int("levels", 0), 3)
        self.assertEqual(job.get("joined", ""), "1.5 2.5")
        self.assertTrue(job.flag("flag_on", False))
        self.assertFalse(job.flag("flag_off", True))
        self.assertTrue(job.flag("missing", True))
        self.assertFalse(job.flag("missing", False))
        self.assertEqual(job.get("unknown_key", ""), "kept")
        self.assertFalse(job.has("not a key value line"))
        self.assertFalse(job.has("empty"))
        self.assertFalse(job.has(""))
        self.assertEqual(job.src_name, "test")
        self.assertIn("ignored line (no '=')", err.getvalue())
        self.assertIn("ignored incomplete line", err.getvalue())
        with self.assertRaises(ValueError):
            job.get_double("system", 0.0)
        self.assertEqual(job.get_double("levels", 0.0), 3.0)

    def test_number_lists(self):
        self.assertEqual(parse_num_list("0.5 1 2.0"), [0.5, 1.0, 2.0])
        with self.assertRaises(ValueError):
            parse_num_list("  ")

    def test_phys_const_keys(self):
        job = JobFile()
        job.load_stream(io.StringIO(
            "mN = 940.0\nmpi = 139.57\ngA = 1.27\nfpi = 92.2\n"
            "hbarC = 197.3\nmassP = 938.27\nr_proton = 0.84\n"
            "r2_neutron = -0.116\n"), "test")
        pc = phys_const_from_job(job)
        self.assertEqual((pc.mass_n, pc.mass_pi, pc.g_a, pc.f_pi),
                         (940.0, 139.57, 1.27, 92.2))
        self.assertEqual((pc.hbar_c, pc.mass_p, pc.proton_charge_radius_fm,
                          pc.neutron_charge_radius_sq_fm2),
                         (197.3, 938.27, 0.84, -0.116))
        alias = JobFile()
        alias.load_stream(io.StringIO("massN = 940.0\nmassPi = 139.57\n"), "test")
        pc2 = phys_const_from_job(alias)
        self.assertEqual((pc2.mass_n, pc2.mass_pi), (940.0, 139.57))
        conflict = JobFile()
        conflict.load_stream(io.StringIO("mN = 940.0\nmassN = 941.0\n"), "test")
        with self.assertRaises(ValueError):
            phys_const_from_job(conflict)
        bad = JobFile()
        bad.load_stream(io.StringIO("mN = -1\n"), "test")
        with self.assertRaises(ValueError):
            phys_const_from_job(bad)

    def test_baseline_and_dump(self):
        self.assertEqual(DEFAULT_PHYS_CONST.dump(),
                         "hbarC:197.3269804,mN:939.0,mpi:138.03,gA:1.29,"
                         "fpi:92.4,massP:938.27208943,r_proton:0.84075,"
                         "r2_neutron:-0.1155")
        self.assertAlmostEqual(DEFAULT_PHYS_CONST.K, 41.46745175056654,
                               places=12)
        self.assertEqual(DEFAULT_PHYS_CONST.fixture_line().split()[1:],
                         ["hbarC=197.3269804", "mN=939.0", "mpi=138.03",
                          "gA=1.29", "fpi=92.4", "massP=938.27208943",
                          "r_proton=0.84075", "r2_neutron=-0.1155"])

    def test_cli_job_matches_flags(self):
        cases = [
            ("deuteron", ["deuteron"],
             "system = deuteron\n"),
            ("triton", ["triton", "--omega0", "0.5"],
             "system = triton\nomega0 = 0.5\n"),
            ("n-alpha", ["n-alpha", "--omega0", "0.25", "--alpha-shapes", "120",
                         "--core-shapes", "8", "--compact-shapes", "60",
                         "--relative-widths", "8"],
             "system = n-alpha\nomega0 = 0.25\nlevels = 1\n"
             "alpha_shapes = 120\ncore_shapes = 8\ncompact_shapes = 60\n"
             "relative_widths = 8\nchannel = both\n"),
            ("a6", ["a6", "--omega0", "2.0", "--levels", "1",
                    "--alpha-shapes", "60", "--core-shapes", "2",
                    "--compact-shapes", "0", "--relative-widths", "3"],
             "system = a6\nomega0 = 2.0\nlevels = 1\nalpha_shapes = 60\n"
             "core_shapes = 2\ncompact_shapes = 0\nrelative_widths = 3\n"),
        ]
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            for name, flags, job_text in cases:
                with self.subTest(system=name):
                    flag_csv = tmp / f"{name}_flags.csv"
                    job_csv = tmp / f"{name}_job.csv"
                    job_file = tmp / f"{name}.job"
                    job_file.write_text(job_text + f"csv = {job_csv}\n")
                    flag = run_cli(*flags, "--csv", str(flag_csv))
                    self.assertEqual(flag.returncode, 0, flag.stderr)
                    job = run_cli("job", str(job_file))
                    self.assertEqual(job.returncode, 0, job.stderr)
                    self.assertEqual(flag_csv.read_bytes(),
                                     job_csv.read_bytes())

    def test_overrides_stdin_and_warnings(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            flag_csv = tmp / "flag.csv"
            ref = run_cli("deuteron", "--csv", str(flag_csv))
            self.assertEqual(ref.returncode, 0, ref.stderr)
            job_csv = tmp / "job.csv"
            job_text = (f"system = deuteron\nlevels = 2\ncsv = {job_csv}\n"
                        f"unknown_key = 1\nbasis = ignored.txt\n")
            job_file = tmp / "deuteron.job"
            job_file.write_text(job_text)
            over = run_cli("job", str(job_file), "levels=1")
            self.assertEqual(over.returncode, 0, over.stderr)
            self.assertEqual(flag_csv.read_bytes(), job_csv.read_bytes())
            self.assertIn("unknown job key 'unknown_key'", over.stderr)
            self.assertIn("job key 'basis' is not used by the Python front-end",
                          over.stderr)
            stdin = run_cli("job", stdin=job_text + "levels = 1\n")
            self.assertEqual(stdin.returncode, 0, stdin.stderr)
            self.assertEqual(flag_csv.read_bytes(), job_csv.read_bytes())
            missing = run_cli("job", stdin="basis = x\n")
            self.assertEqual(missing.returncode, 2)
            bad = run_cli("job", stdin="system = triton\nmN = 940\nmassN = 941\n")
            self.assertEqual(bad.returncode, 2)
            absent = run_cli("job", str(tmp / "absent.job"))
            self.assertEqual(absent.returncode, 2)

    def test_physconst_override_changes_energy(self):
        job_text = "system = deuteron\ncsv = {}\n"
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            outputs = []
            for mass in ("939.0", "940.0"):
                out = tmp / f"deuteron_{mass}.csv"
                result = run_cli("job", stdin=job_text.format(out) + f"mN = {mass}\n")
                self.assertEqual(result.returncode, 0, result.stderr)
                outputs.append(out.read_text())
            self.assertNotEqual(outputs[0], outputs[1])
            self.assertIn("-0.57685", outputs[0])  # separable deuteron at 1e-8


if __name__ == "__main__":
    unittest.main()
