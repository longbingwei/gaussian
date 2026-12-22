#!/usr/bin/env python3
"""Tests for scripts/gausscode_report.py (O47, R171)."""

import contextlib
import csv
import importlib.util
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "gausscode_report.py"
sys.path.insert(0, str(ROOT / "scripts"))

import gausscode_report as report  # noqa: E402

PERTURBATIVE_HEADER = [
    "system", "channel", "h0_mev", "index", "shapes", "reference_rank",
    "total_rank", "response_dimension", "e0_mev", "e1_mev", "e2_direct_mev",
    "e2_iter_mev", "e2_mev", "cumulative_mev", "matter_radius_fm",
    "delta_matter_radius_fm", "point_proton_radius_fm",
    "delta_point_proton_radius_fm", "charge_radius_fm",
    "delta_charge_radius_fm", "has_w2", "w2_deferred_terms", "prescription",
    "four_nf", "iteration", "response_svm", "response_svm_kets", "e_h0_mev",
    "e_w1_mev", "e_w2_mev", "delta_e_w1_mev", "delta_e_w2_mev",
    "d_wave_probability", "tensor_mode", "pieces", "h0_table_sha256",
    "w1_table_sha256", "w2_table_sha256", "consumed_blocks",
    "ignored_blocks", "reference_blocks", "force_set", "h0_model",
    "parameter_set", "three_nf", "pair_h0", "pair_w1"]


def write_headers_and_rows(path, header, rows):
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\r\n")
        writer.writerow(header)
        writer.writerows(rows)


def run_main(args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = report.main(args)
    return code, out.getvalue(), err.getvalue()


class ReportTests(unittest.TestCase):
    def test_read_committed_examples(self):
        header, rows = report.read_csv(ROOT / "examples" / "deuteron.csv")
        self.assertEqual(len(header), 16)
        self.assertEqual(len(rows), 6)
        self.assertEqual(header[0], "system")
        self.assertEqual(rows[0][0], "deuteron")
        header2, rows2 = report.read_csv(
            ROOT / "examples" / "a6_convergence.csv")
        self.assertEqual(len(header2), 16)
        self.assertEqual(len(rows2), 36)

    def test_filter_select_sort_and_render(self):
        header, rows = report.read_csv(
            ROOT / "examples" / "a6_convergence.csv")
        filtered = report.filter_rows(header, rows,
                                      ["shapes=412,1102"])
        self.assertEqual(len(filtered), 24)
        filtered = report.filter_rows(header, rows,
                                      ["shapes=902", "h0_mev=0.5"])
        self.assertEqual(len(filtered), 2)
        select_header, select_rows = report.select_columns(
            header, filtered,
            ["system", "channel", "h0_mev", "energy_mev"])
        self.assertEqual(select_header,
                         ["system", "channel", "h0_mev", "energy_mev"])
        sorted_rows = report.sort_rows(
            select_header, select_rows, ["energy_mev:desc"])
        energies = [float(row[3]) for row in sorted_rows]
        self.assertEqual(energies, sorted(energies, reverse=True))
        text = report.render_text(select_header, sorted_rows)
        lines = text.splitlines()
        self.assertEqual(len(lines), 3)
        self.assertTrue(all(line == line.rstrip() for line in lines))
        self.assertIn("energy_mev", lines[0])
        markdown = report.render_markdown(select_header, sorted_rows)
        md_lines = markdown.splitlines()
        self.assertEqual(len(md_lines), 4)
        self.assertTrue(md_lines[0].startswith("| system |"))
        self.assertIn("---:", md_lines[1])

    def test_numeric_filter_and_sort(self):
        header, rows = report.read_csv(
            ROOT / "examples" / "a6_convergence.csv")
        matched = report.filter_rows(header, rows, ["h0_mev=0.50"])
        self.assertEqual(len(matched), 6)
        sorted_rows = report.sort_rows(header, rows, ["h0_mev", "energy_mev"])
        self.assertEqual(sorted_rows[0][header.index("h0_mev")], "0.25")
        self.assertEqual(sorted_rows[1][header.index("h0_mev")], "0.25")
        self.assertLessEqual(
            float(sorted_rows[0][header.index("energy_mev")]),
            float(sorted_rows[1][header.index("energy_mev")]))

    def test_perturbative_47_columns_and_compare(self):
        self.assertEqual(len(PERTURBATIVE_HEADER), 47)
        row_a = {name: "" for name in PERTURBATIVE_HEADER}
        row_a.update({
            "system": "deuteron", "channel": "1S0", "h0_mev": "0.5",
            "index": "0", "shapes": "4", "e0_mev": "-10.0",
            "e1_mev": "-2.0", "e2_mev": "-0.25", "cumulative_mev": "-12.25",
            "matter_radius_fm": "1.4", "delta_matter_radius_fm": "0.01",
            "has_w2": "true", "force_set": "0", "h0_model": "su4-common",
            "parameter_set": "set0-cli", "three_nf": "none",
            "pair_h0": "common:-30.0,range:2.0",
            "pair_w1": "singlet:-12.0,triplet:-6.0,range:1.7",
            "response_svm": "off"})
        row_b = dict(row_a)
        row_b.update({"channel": "3S1", "e0_mev": "-10.5", "e1_mev": "-1.5"})
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            first = tmp / "a.csv"
            second = tmp / "b.csv"
            write_headers_and_rows(
                first, PERTURBATIVE_HEADER,
                [[row_a[name] for name in PERTURBATIVE_HEADER],
                 [row_b[name] for name in PERTURBATIVE_HEADER]])
            header, rows = report.read_csv(first)
            self.assertEqual(len(header), 47)
            self.assertEqual(len(rows), 2)
            self.assertEqual(report.filter_rows(header, rows,
                                                ["channel=3S1"]),
                             [rows[1]])
            changed_a = dict(row_a)
            changed_a["e0_mev"] = "-9.999"
            changed_a["e1_mev"] = "-2.002"
            changed_b = dict(row_b)
            changed_b["e0_mev"] = "-10.499"
            write_headers_and_rows(
                second, PERTURBATIVE_HEADER,
                [[changed_a[name] for name in PERTURBATIVE_HEADER],
                 [changed_b[name] for name in PERTURBATIVE_HEADER]])
            header_b, rows_b = report.read_csv(second)
            header_c, rows_c, summary = report.compare_tables(
                header, rows, header_b, rows_b)
            self.assertEqual(header_c[:4],
                             ["system", "channel", "h0_mev", "index"])
            self.assertIn("d_e0_mev", header_c)
            self.assertIn("d_e1_mev", header_c)
            e0_idx = header_c.index("d_e0_mev")
            e1_idx = header_c.index("d_e1_mev")
            self.assertEqual(rows_c[0][e0_idx], "0.001")
            self.assertEqual(rows_c[0][e1_idx], "-0.002")
            self.assertAlmostEqual(summary["e0_mev"], 0.001)
            self.assertAlmostEqual(summary["e1_mev"], 0.002)
            code, out, err = run_main(
                [str(first), str(second), "--compare", "--format", "markdown"])
            self.assertEqual(code, 0, err)
            self.assertIn("|---", out)
            self.assertIn("max |d_e0_mev| = 0.001", out)

    def test_compare_deuteron_and_key_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            source = ROOT / "examples" / "deuteron.csv"
            header, rows = report.read_csv(source)
            energy = header.index("energy_mev")
            rows[2][energy] = str(float(rows[2][energy]) + 0.5)
            changed = tmp / "changed.csv"
            write_headers_and_rows(changed, header, rows)
            key = ("system,channel,h0_mev,index,force,range_fm,"
                   "strength_mev,spin_mev")
            code, out, err = run_main(
                [str(source), str(changed), "--compare", "--key", key])
            self.assertEqual(code, 0, err)
            self.assertIn("d_energy_mev", out)
            self.assertIn("summary: max |d_energy_mev| = 0.5", out)
            code, _, err = run_main([str(source), str(changed), "--compare"])
            self.assertEqual(code, 2)
            self.assertIn("duplicate key row", err)
            code, _, err = run_main([str(source), str(changed), "--compare",
                                     "--key", "system,missing"])
            self.assertEqual(code, 2)
            self.assertIn("key column not present in both files", err)

    def test_combine_multiple_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            header = ["system", "channel", "energy_mev"]
            first = tmp / "one.csv"
            second = tmp / "two.csv"
            write_headers_and_rows(first, header, [["a", "0", "-1.0"]])
            write_headers_and_rows(second, header, [["a", "1", "-2.0"]])
            code, out, err = run_main(
                [str(first), str(second), "--columns", "source,channel,energy_mev"])
            self.assertEqual(code, 0, err)
            lines = out.splitlines()
            self.assertEqual(len(lines), 3)
            self.assertIn("source", lines[0])
            self.assertIn("one.csv", lines[1])
            self.assertIn("two.csv", lines[2])

    def test_cli_errors_and_list_columns(self):
        deuteron = str(ROOT / "examples" / "deuteron.csv")
        code, out, err = run_main([deuteron, "--list-columns"])
        self.assertEqual(code, 0)
        self.assertEqual(len(out.strip().split(",")), 16)
        code, _, err = run_main([deuteron, "--columns", "bogus"])
        self.assertEqual(code, 2)
        self.assertIn("unknown column", err)
        code, _, err = run_main([deuteron, "--sort", "bogus"])
        self.assertEqual(code, 2)
        self.assertIn("unknown sort column", err)
        code, _, err = run_main([deuteron, "--compare"])
        self.assertEqual(code, 2)
        self.assertIn("exactly two files", err)
        code, _, err = run_main([str(ROOT / "examples" / "missing.csv")])
        self.assertEqual(code, 2)

    def test_cli_subprocess_markdown(self):
        result = subprocess.run(
            [sys.executable, str(SCRIPT),
             str(ROOT / "examples" / "deuteron.csv"),
             "--format", "markdown",
             "--columns", "system,channel,force,energy_mev",
             "--filter", "force=local"],
            cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = result.stdout.splitlines()
        self.assertEqual(len(lines), 5)
        self.assertTrue(lines[0].startswith("| system | channel | force |"))
        self.assertTrue(all("local" in line for line in lines[2:]))

    def test_plot_optional(self):
        header, rows = report.read_csv(ROOT / "examples" / "a6_convergence.csv")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "plot.png"
            if importlib.util.find_spec("matplotlib") is None:
                with self.assertRaises(RuntimeError):
                    report.plot_columns(header, rows, "h0_mev", "energy_mev",
                                        out)
            else:
                report.plot_columns(header, rows, "h0_mev", "energy_mev", out)
                self.assertGreater(out.stat().st_size, 0)

    def test_compare_sort(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            header = ["system", "channel", "h0_mev", "index", "energy_mev"]
            first = tmp / "a.csv"
            second = tmp / "b.csv"
            write_headers_and_rows(first, header, [
                ["x", "0", "0.5", "0", "-1.0"],
                ["x", "1", "0.5", "0", "-2.0"],
            ])
            write_headers_and_rows(second, header, [
                ["x", "0", "0.5", "0", "-0.5"],
                ["x", "1", "0.5", "0", "-4.0"],
            ])
            code, out, err = run_main(
                [str(first), str(second), "--compare",
                 "--sort", "d_energy_mev:asc"])
            self.assertEqual(code, 0, err)
            lines = out.splitlines()
            self.assertEqual(len(lines), 4)
            self.assertIn("-2", lines[1])
            self.assertIn("0.5", lines[2])
            self.assertTrue(lines[3].startswith("summary: max |d_energy_mev|"))

    def test_plot_uses_filtered_sorted_rows(self):
        captured = {}
        original = report.plot_columns

        def fake(header, rows, x_name, y_name, out_path):
            captured["header"] = list(header)
            captured["rows"] = [list(row) for row in rows]
            captured["xy"] = (x_name, y_name)

        report.plot_columns = fake
        try:
            code, _, err = run_main(
                [str(ROOT / "examples" / "a6_convergence.csv"),
                 "--filter", "shapes=412",
                 "--sort", "energy_mev",
                 "--columns", "system,energy_mev",
                 "--plot", "h0_mev,energy_mev",
                 "--plot-out", "unused.png"])
        finally:
            report.plot_columns = original
        self.assertEqual(code, 0, err)
        self.assertEqual(captured["xy"], ("h0_mev", "energy_mev"))
        self.assertEqual(len(captured["rows"]), 12)
        header = captured["header"]
        self.assertIn("h0_mev", header)
        idx = header.index("energy_mev")
        energies = [float(row[idx]) for row in captured["rows"]]
        self.assertEqual(energies, sorted(energies))

    def test_no_legacy_import(self):
        source = SCRIPT.read_text()
        self.assertNotIn("fewbody_cg", source)


if __name__ == "__main__":
    unittest.main()
