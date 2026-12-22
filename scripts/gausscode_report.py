#!/usr/bin/env python3
"""Standalone CSV report tool for gausscode output (O47, R171).

Reads existing gausscode CSV files (16-column dense solve rows or
47-column perturbative rows) by header name and renders aligned text or
Markdown tables. Supports column selection/reordering, filtering, sorting
and two-file comparison with numeric deltas. The core uses the standard
library only; plotting is optional and requires matplotlib. It never runs
the solver and never imports the frozen legacy Python package.
"""

import argparse
import csv
import sys
from pathlib import Path


def number(text):
    """Return float(text) or None when the text is not a number."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def read_csv(path):
    """Read a gausscode CSV file; return (header, rows) as text fields."""
    with open(path, newline="") as stream:
        raw = [row for row in csv.reader(stream) if row]
    if not raw:
        raise ValueError(f"{path}: empty CSV file")
    header = raw[0]
    if len(set(header)) != len(header):
        raise ValueError(f"{path}: duplicate column names")
    rows = []
    for index, row in enumerate(raw[1:], 2):
        if len(row) != len(header):
            raise ValueError(
                f"{path}: line {index} has {len(row)} fields, expected "
                f"{len(header)}")
        rows.append(row)
    return header, rows


def select_columns(header, rows, columns):
    """Select and reorder columns by header name."""
    if not columns:
        return header, rows
    missing = [name for name in columns if name not in header]
    if missing:
        raise ValueError("unknown column(s): " + ", ".join(missing))
    indices = [header.index(name) for name in columns]
    return list(columns), [[row[i] for i in indices] for row in rows]


def filter_rows(header, rows, filters):
    """Keep rows matching every COL=VALUE[,VALUE] filter (numeric aware)."""
    out = rows
    for spec in filters or []:
        if "=" not in spec:
            raise ValueError(f"filter expects column=value[,value]: {spec}")
        name, raw = spec.split("=", 1)
        name = name.strip()
        if name not in header:
            raise ValueError(f"unknown filter column: {name}")
        col = header.index(name)
        wanted = [part.strip() for part in raw.split(",")]
        wanted_num = [number(part) for part in wanted]

        def matches(row, col=col, wanted=wanted, wanted_num=wanted_num):
            cell = row[col]
            if cell in wanted:
                return True
            value = number(cell)
            if value is None:
                return False
            return any(num is not None and value == num
                       for num in wanted_num)

        out = [row for row in out if matches(row)]
    return out


def sort_rows(header, rows, specs):
    """Sort rows by COL[:asc|desc] specs (numeric-aware, stable)."""
    out = list(rows)

    def key_value(cell):
        value = number(cell)
        return (0, value) if value is not None else (1, cell)

    for spec in reversed(specs or []):
        desc = False
        name = spec
        lower = spec.lower()
        if lower.endswith(":desc"):
            desc = True
            name = spec[:-5]
        elif lower.endswith(":asc"):
            name = spec[:-4]
        if name not in header:
            raise ValueError(f"unknown sort column: {name}")
        idx = header.index(name)
        out.sort(key=lambda row, i=idx: key_value(row[i]), reverse=desc)
    return out


def numeric_columns(header, rows):
    """Boolean right-alignment mask: all non-empty cells parse as numbers."""
    right = []
    for i in range(len(header)):
        cells = [row[i] for row in rows if row[i] != ""]
        right.append(bool(cells) and all(number(c) is not None for c in cells))
    return right


def render_text(header, rows):
    """Render an aligned fixed-width text table without trailing spaces."""
    right = numeric_columns(header, rows)
    widths = [len(name) for name in header]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))

    def format_row(cells):
        parts = []
        last = len(cells) - 1
        for i, cell in enumerate(cells):
            pad = " " * (widths[i] - len(cell))
            if right[i]:
                parts.append(pad + cell)
            elif i == last:
                parts.append(cell)
            else:
                parts.append(cell + pad)
        return "  ".join(parts)

    lines = [format_row(header)]
    lines.extend(format_row(row) for row in rows)
    return "\n".join(lines)


def render_markdown(header, rows):
    """Render a Markdown table with numeric columns right-aligned."""
    right = numeric_columns(header, rows)

    def escape(text):
        return text.replace("|", "\\|")

    lines = ["| " + " | ".join(escape(name) for name in header) + " |",
             "|" + "|".join("---:" if flag else "---" for flag in right) + "|"]
    for row in rows:
        lines.append("| " + " | ".join(escape(cell) for cell in row) + " |")
    return "\n".join(lines)


def combine_tables(tables):
    """Stack files with identical headers, prefixing a source column."""
    header0 = tables[0][1]
    for path, header, _ in tables[1:]:
        if header != header0:
            raise ValueError(
                "multiple files need identical headers (or use --compare): "
                f"{path}")
    out_header = ["source"] + list(header0)
    out_rows = []
    for path, _, rows in tables:
        name = Path(path).name
        for row in rows:
            out_rows.append([name] + row)
    return out_header, out_rows


def compare_tables(header_a, rows_a, header_b, rows_b, key_columns=None):
    """Compare two tables row-by-row on key columns; return delta table."""
    common = [name for name in header_a if name in set(header_b)]
    if key_columns:
        keys = list(key_columns)
    else:
        keys = [name for name in ("system", "channel", "h0_mev", "index")
                if name in common]
    if not keys:
        raise ValueError(
            "compare needs key columns (default system/channel/h0_mev/index); "
            "pass --key COLS")
    for name in keys:
        if name not in common:
            raise ValueError(f"key column not present in both files: {name}")

    def key_value(cell):
        value = number(cell)
        return ("n", value) if value is not None else ("s", cell)

    def index_rows(header, rows, label):
        indices = [header.index(name) for name in keys]
        table = {}
        for row in rows:
            key = tuple(key_value(row[i]) for i in indices)
            if key in table:
                raise ValueError(f"{label}: duplicate key row {key}")
            table[key] = row
        return table

    table_a = index_rows(header_a, rows_a, "first file")
    table_b = index_rows(header_b, rows_b, "second file")
    missing = len(set(table_a) - set(table_b))
    extra = len(set(table_b) - set(table_a))
    if missing or extra:
        raise ValueError(
            f"compare row keys differ: {missing} missing in second file, "
            f"{extra} extra in second file")

    value_columns = []
    for name in common:
        if name in keys:
            continue
        ia = header_a.index(name)
        ib = header_b.index(name)
        if all(number(row[ia]) is not None for row in rows_a) and \
           all(number(row[ib]) is not None for row in rows_b):
            value_columns.append(name)

    out_header = keys + ["d_" + name for name in value_columns]
    out_rows = []
    max_abs = {name: 0.0 for name in value_columns}
    for row_a in rows_a:
        key = tuple(key_value(row_a[header_a.index(name)]) for name in keys)
        row_b = table_b[key]
        row = [row_a[header_a.index(name)] for name in keys]
        for name in value_columns:
            delta = (number(row_b[header_b.index(name)]) -
                     number(row_a[header_a.index(name)]))
            max_abs[name] = max(max_abs[name], abs(delta))
            row.append(f"{delta:.6g}")
        out_rows.append(row)
    return out_header, out_rows, max_abs


def plot_columns(header, rows, x_name, y_name, out_path):
    """Optional X/Y plot of numeric columns (requires matplotlib)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:  # pragma: no cover - depends on environment
        raise RuntimeError("plotting requires matplotlib") from exc
    if x_name not in header or y_name not in header:
        raise ValueError("plot columns must exist in the first file")
    xs, ys = [], []
    for row in rows:
        x = number(row[header.index(x_name)])
        y = number(row[header.index(y_name)])
        if x is None or y is None:
            continue
        xs.append(x)
        ys.append(y)
    fig, ax = plt.subplots()
    ax.plot(xs, ys, marker="o")
    ax.set_xlabel(x_name)
    ax.set_ylabel(y_name)
    fig.savefig(out_path)
    plt.close(fig)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Render or compare gausscode CSV output by header name.")
    parser.add_argument("files", nargs="+", help="CSV file(s) to read")
    parser.add_argument("--columns", help="comma-separated columns to select")
    parser.add_argument("--filter", action="append", default=[],
                        metavar="COL=V[,V...]", help="repeatable row filter")
    parser.add_argument("--sort", action="append", default=[],
                        metavar="COL[:asc|desc]", help="repeatable sort key")
    parser.add_argument("--format", choices=("text", "markdown"),
                        default="text", help="table format (default text)")
    parser.add_argument("--compare", action="store_true",
                        help="compare two files and print numeric deltas")
    parser.add_argument("--key", help="comma-separated key columns for --compare")
    parser.add_argument("--plot", metavar="XCOL,YCOL",
                        help="optional plot of the first file")
    parser.add_argument("--plot-out", default="report.png",
                        help="plot output path (default report.png)")
    parser.add_argument("--list-columns", action="store_true",
                        help="print the first file's column names and exit")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        tables = [(path, *read_csv(path)) for path in args.files]
        if args.list_columns:
            print(",".join(tables[0][1]))
            return 0
        summary = {}
        if args.compare:
            if len(tables) != 2:
                raise ValueError("--compare needs exactly two files")
            rows_a = filter_rows(tables[0][1], tables[0][2], args.filter)
            rows_b = filter_rows(tables[1][1], tables[1][2], args.filter)
            keys = ([part.strip() for part in args.key.split(",")]
                    if args.key else None)
            header, rows, summary = compare_tables(
                tables[0][1], rows_a, tables[1][1], rows_b, keys)
        else:
            if len(tables) == 1:
                header, rows = tables[0][1], tables[0][2]
            else:
                header, rows = combine_tables(tables)
            rows = filter_rows(header, rows, args.filter)
        rows = sort_rows(header, rows, args.sort)
        plot_header, plot_rows = header, rows
        if args.columns:
            columns = [part.strip() for part in args.columns.split(",")]
            header, rows = select_columns(header, rows, columns)
        if args.plot:
            if args.compare or len(tables) != 1:
                raise ValueError("--plot reads a single file only")
            if "," not in args.plot:
                raise ValueError("--plot expects XCOL,YCOL")
            x_name, y_name = [part.strip() for part in args.plot.split(",", 1)]
            plot_columns(plot_header, plot_rows, x_name, y_name,
                         args.plot_out)
        renderer = render_markdown if args.format == "markdown" else render_text
        print(renderer(header, rows))
        if args.compare:
            for name, value in summary.items():
                print(f"summary: max |d_{name}| = {value:.6g}")
        return 0
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"gausscode_report: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
