#!/usr/bin/env python3
"""Line counts for production, test and script code in gausscode.

Usage:

    scripts/count_lines.py [path ...] [--by-dir]

With no path the repository root (the parent of this script's directory) is
counted.  Files are classified into three categories plus an `other`
fallback when scanning an arbitrary tree:

  production  cpp/inc/gausscode, cpp/src, cpp/app and cpp/tools
  test        cpp/tests
  script      scripts and shell scripts (.sh/.bash) such as
              docs/build_note.sh

Counted extensions: C++ = .cpp .cc .cxx .h .hh .hpp, Python = .py,
Shell = .sh .bash; .git, __pycache__, build/product directories, virtual
environments and the frozen `legacy/` tree are skipped.  Lines follow the
editor convention: a final unterminated line counts (wc -l would drop it).
"""

import argparse
import os

CPP_EXTS = {".cpp", ".cc", ".cxx", ".h", ".hh", ".hpp"}
PY_EXTS = {".py"}
SHELL_EXTS = {".sh", ".bash"}
PRUNE = {
    ".git",
    "__pycache__",
    "obj",
    "bin",
    "build",
    ".venv",
    "venv",
    ".tox",
    ".mypy_cache",
    ".pytest_cache",
    ".ruff_cache",
    "node_modules",
}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEGACY_ROOT = os.path.join(ROOT, "legacy")
CATEGORY_ORDER = ("production", "test", "script", "other")


def is_legacy(path):
    """Whether path is the repository's frozen legacy/ tree."""
    resolved = os.path.realpath(path)
    try:
        return os.path.commonpath([resolved, LEGACY_ROOT]) == LEGACY_ROOT
    except ValueError:
        return False


def count_lines(path):
    """Lines in one file: newline separators plus a final fragment."""
    with open(path, "rb") as f:
        data = f.read()
    if not data:
        return 0
    return data.count(b"\n") + (0 if data.endswith(b"\n") else 1)


def language(name):
    """'C++', 'Python', 'Shell', or None for a file name."""
    ext = os.path.splitext(name)[1].lower()
    if ext in CPP_EXTS:
        return "C++"
    if ext in PY_EXTS:
        return "Python"
    if ext in SHELL_EXTS:
        return "Shell"
    return None


def _relative_parts(path, root):
    """Path parts relative to the repository root, else to the scan root."""
    resolved = os.path.realpath(path)
    try:
        if os.path.commonpath([resolved, ROOT]) == ROOT:
            return os.path.relpath(resolved, ROOT).split(os.sep)
    except ValueError:
        pass
    try:
        return os.path.relpath(resolved, os.path.realpath(root)).split(os.sep)
    except ValueError:
        return [os.path.basename(resolved)]


def category(path, root):
    """Classify a counted file as production, test, script or other."""
    rel = _relative_parts(path, root)
    if rel and rel[0] != "..":
        parts = rel
        if len(parts) >= 2 and parts[0] == "cpp" and parts[1] == "tests":
            return "test"
        if (
            len(parts) >= 2
            and parts[0] == "cpp"
            and parts[1] in {"inc", "src", "app", "tools"}
        ):
            return "production"
        if parts and parts[0] == "scripts":
            return "script"
        if os.path.splitext(path)[1].lower() in SHELL_EXTS:
            return "script"
    # Arbitrary external trees: use conventional directory names.
    if "tests" in rel or "test" in rel:
        return "test"
    if "scripts" in rel or "script" in rel:
        return "script"
    if os.path.splitext(path)[1].lower() in SHELL_EXTS:
        return "script"
    return "production"


def scan(root):
    """[(category, language, path, lines)] for source files under root."""
    found = []
    if is_legacy(root):
        return found
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(
            d
            for d in dirnames
            if d not in PRUNE and not is_legacy(os.path.join(dirpath, d))
        )
        for name in sorted(filenames):
            lang = language(name)
            if lang is None:
                continue
            path = os.path.join(dirpath, name)
            found.append((category(path, root), lang, path, count_lines(path)))
    return found


def aggregate(entries, key):
    """{key(entry): [files, lines]} over the entries."""
    out = {}
    for entry in entries:
        slot = out.setdefault(key(entry), [0, 0])
        slot[0] += 1
        slot[1] += entry[3]
    return out


def print_table(rows, indent="  "):
    """Rows of (label, [files, lines]) as a small aligned table."""
    width = max([len(label) for label, _ in rows] + [5])
    for label, (files, lines) in rows:
        print(
            "%s%-*s %6d files %9d lines"
            % (indent, width, label, files, lines)
        )


def directory_label(path, root):
    """Classification directory label for --by-dir."""
    parts = _relative_parts(path, root)
    if len(parts) >= 2 and parts[0] == "cpp":
        return "/".join(parts[:2])
    return parts[0] if parts else "(root)"


def main():
    parser = argparse.ArgumentParser(
        description="Line counts for production, test and script code."
    )
    parser.add_argument(
        "paths",
        nargs="*",
        help="trees to scan (default: the gausscode repository root)",
    )
    parser.add_argument(
        "--by-dir",
        action="store_true",
        help="break the totals down by classification directory (single path)",
    )
    args = parser.parse_args()
    roots = args.paths or [ROOT]
    for root in roots:
        if not os.path.isdir(root):
            parser.error("not a directory: %s" % root)
    if args.by_dir and len(roots) != 1:
        parser.error("--by-dir needs a single path")

    entries = []
    for root in roots:
        entries.extend(scan(root))
    print("count_lines: %s" % ", ".join(roots))

    by_cat = aggregate(entries, lambda e: e[0])
    by_lang = aggregate(entries, lambda e: e[1])
    by_cat_lang = aggregate(entries, lambda e: (e[0], e[1]))
    rows = []
    for cat in CATEGORY_ORDER:
        langs = sorted(lang for cat2, lang in by_cat_lang if cat2 == cat)
        if not langs:
            continue
        for lang in langs:
            files, lines = by_cat_lang[(cat, lang)]
            rows.append(("%-12s %-7s" % (cat, lang), [files, lines]))
        files, lines = by_cat[cat]
        rows.append(("%-12s %-7s" % (cat, "total"), [files, lines]))
    total_files = sum(files for files, _ in by_cat.values())
    total_lines = sum(lines for _, lines in by_cat.values())
    rows.append(("total", [total_files, total_lines]))
    print("\n  by category and language:")
    print_table(rows)

    lang_rows = [
        (lang, [files, lines])
        for lang, (files, lines) in sorted(by_lang.items())
    ]
    lang_rows.append(("total", [total_files, total_lines]))
    print("\n  by language:")
    print_table(lang_rows)

    if args.by_dir:
        root = roots[0]
        by_dir = aggregate(entries, lambda e: directory_label(e[2], root))
        print("\n  by directory:")
        print_table(sorted(by_dir.items()))


if __name__ == "__main__":
    main()
