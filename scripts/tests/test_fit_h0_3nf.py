#!/usr/bin/env python3
"""Tests for scripts/fit_h0_3nf.py (standard-library fake binary)."""

import contextlib
import io
import math
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import fit_h0_3nf  # noqa: E402


def make_fake_binary(directory):
    binary = Path(directory) / "fake_gausscode_expert"
    binary.write_text(
        "#!/usr/bin/env python3\n"
        "import csv, sys\n"
        "args = sys.argv[1:]\n"
        "if not args or args[0] != 'solve':\n"
        "    sys.exit(3)\n"
        "csv_path = None\n"
        "strength = 0.0\n"
        "pair_h0 = None\n"
        "for i, arg in enumerate(args):\n"
        "    if arg == '--csv':\n"
        "        csv_path = args[i + 1]\n"
        "    elif arg == '--pair-h0':\n"
        "        pair_h0 = args[i + 1]\n"
        "    elif arg == '--term':\n"
        "        parts = args[i + 1].split(',')\n"
        "        if len(parts) == 3 and parts[0] == '3':\n"
        "            strength = float(parts[2])\n"
        "if pair_h0 is None:\n"
        "    sys.exit(4)\n"
        "if csv_path:\n"
        "    with open(csv_path, 'w', newline='') as stream:\n"
        "        writer = csv.writer(stream)\n"
        "        writer.writerow(['system', 'channel', 'e0_mev'])\n"
        "        writer.writerow(['triton', 'A=3 L=0', repr(-10.0 + strength)])\n"
        "sys.exit(0)\n"
    )
    binary.chmod(0o755)
    return binary


def write_inventory(path, include_h0_range=True, include_h0_strength=True):
    lines = [
        "gausscode operator inventory v1",
        "force_set = 0",
        "parameter_set = test",
        "h0_model = su4-common",
        "term label=nn-h0 kind=NNCommon placement=H0 "
        + ("strength=-17.0" if include_h0_strength else "")
        + (" range_fm=2.0" if include_h0_range else "")
        + " regulator=none source=test",
    ]
    Path(path).write_text("\n".join(lines) + "\n")


def run_main(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = fit_h0_3nf.main(argv)
    return code, out.getvalue(), err.getvalue()


class TestFitH03nf(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.binary = make_fake_binary(self.tmp)
        self.basis = self.tmp / "basis.txt"
        self.basis.write_text("# fake basis\n")
        self.inventory = self.tmp / "inventory.inv"
        write_inventory(self.inventory)

    def tearDown(self):
        self._tmp.cleanup()

    def parse_values(self, text):
        values = {}
        for line in text.splitlines():
            if " = " in line:
                key, value = line.split(" = ", 1)
                values[key] = value
        return values

    def test_derives_force_set_and_kappa_and_fits_positive(self):
        code, out, err = run_main([
            "--inventory", str(self.inventory),
            "--basis", str(self.basis),
            "--binary", str(self.binary),
            "--target", "-8.0",
            "--tol", "1e-9",
        ])
        self.assertEqual(code, 0, err)
        values = self.parse_values(out)
        self.assertEqual(values["force_set"], "0")
        self.assertEqual(values["pair_h0"], "-17,2,-17,2")
        self.assertAlmostEqual(float(values["kappa_fm2"]), 1.0, places=12)
        self.assertAlmostEqual(float(values["fitted_strength_mev"]), 2.0,
                               places=6)
        self.assertAlmostEqual(float(values["e0_mev"]), -8.0, places=5)
        self.assertIn("term label=3nf-h0 kind=Scalar3NF placement=H0",
                      out)
        self.assertIn("kappa_fm2=1 ", out)
        self.assertIn("source=fit-B3H-8MeV", out)

    def test_override_force_set_kappa_and_negative_direction(self):
        code, out, err = run_main([
            "--inventory", str(self.inventory),
            "--basis", str(self.basis),
            "--binary", str(self.binary),
            "--force-set", "1",
            "--kappa", "2.5",
            "--target", "-12.0",
            "--tol", "1e-9",
        ])
        self.assertEqual(code, 0, err)
        values = self.parse_values(out)
        self.assertEqual(values["force_set"], "1")
        self.assertAlmostEqual(float(values["kappa_fm2"]), 2.5, places=12)
        self.assertAlmostEqual(float(values["fitted_strength_mev"]), -2.0,
                               places=6)
        self.assertAlmostEqual(float(values["e0_mev"]), -12.0, places=5)

    def test_missing_kappa_source_and_binary_errors(self):
        no_range = self.tmp / "no_range.inv"
        write_inventory(no_range, include_h0_range=False)
        code, _, err = run_main([
            "--inventory", str(no_range),
            "--basis", str(self.basis),
            "--binary", str(self.binary),
        ])
        self.assertEqual(code, 2)
        self.assertIn("cannot derive kappa", err)
        no_strength = self.tmp / "no_strength.inv"
        write_inventory(no_strength, include_h0_strength=False)
        code, _, err = run_main([
            "--inventory", str(no_strength),
            "--basis", str(self.basis),
            "--binary", str(self.binary),
        ])
        self.assertEqual(code, 2)
        self.assertIn("cannot derive --pair-h0", err)
        code, out, err = run_main([
            "--inventory", str(no_strength),
            "--basis", str(self.basis),
            "--pair-h0", "-17,2,-17,2",
            "--target", "-8.0",
            "--tol", "1e-9",
            "--binary", str(self.binary),
        ])
        self.assertEqual(code, 0, err)
        values = self.parse_values(out)
        self.assertEqual(values["pair_h0"], "-17,2,-17,2")
        self.assertAlmostEqual(float(values["fitted_strength_mev"]), 2.0,
                               places=6)
        code, _, err = run_main([
            "--inventory", str(self.inventory),
            "--basis", str(self.basis),
            "--binary", str(self.tmp / "missing"),
        ])
        self.assertEqual(code, 2)
        self.assertIn("not found", err)


if __name__ == "__main__":
    unittest.main(verbosity=2)
