#!/usr/bin/env bash
# Build docs/CG_FewBody.pdf and docs/physics.pdf cleanly in a temporary
# directory and check [eq:...] label cross-references between the notes
# and the C++/legacy/cgv2 code.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DOCS="$ROOT/docs"
NOTE_TEX=("$DOCS/CG_FewBody.tex" "$DOCS/physics.tex")
SEARCH_DIRS=("$ROOT/cpp" "$ROOT/cgv2" "$ROOT/legacy/fewbody_cg" \
  "$ROOT/legacy/tests")

# 1. Equation label cross-check. Code comments cite the LaTeX notes by
# label; labels are unique across the notes. Missing labels are fatal; the
# documented note-only labels (physics-only formulas and reserved future
# EFT phases) are reported; any other uncited label is fatal too.
allowed_note_only=" eq:ope-global-vector eq:ope-schwinger eq:ope-source eq:sep-pair-a eq:sep-pair-re "
missing=0
duplicates=$(grep -hoE '\\label\{eq:[A-Za-z0-9-]+\}' "${NOTE_TEX[@]}" |
  sort | uniq -d)
if [ -n "$duplicates" ]; then
  echo "label check FAILED: duplicate labels across notes: $duplicates" >&2
  exit 1
fi
while IFS= read -r label; do
  if ! grep -qF "\\label{$label}" "${NOTE_TEX[@]}"; then
    echo "MISSING $label" >&2
    missing=1
  fi
done < <(grep -rhoE --include='*.cpp' --include='*.h' --include='*.py' \
  '\[eq:[A-Za-z0-9-]+\]' "${SEARCH_DIRS[@]}" | sort -u | tr -d '[]')

uncited=()
unexpected=()
while IFS= read -r label; do
  if ! grep -rqF --include='*.cpp' --include='*.h' --include='*.py' \
      "[$label]" "${SEARCH_DIRS[@]}"; then
    uncited+=("$label")
    if [[ "$allowed_note_only" != *" $label "* ]]; then
      unexpected+=("$label")
    fi
  fi
done < <(grep -hoE '\\label\{eq:[A-Za-z0-9-]+\}' "${NOTE_TEX[@]}" |
  sed 's/^\\label{\(.*\)}$/\1/' | sort -u)

if [ "$missing" -ne 0 ]; then
  echo "label check FAILED: dangling [eq:...] citations" >&2
  exit 1
fi
if [ "${#uncited[@]}" -ne 0 ]; then
  echo "note-only labels (not cited from code): ${uncited[*]}"
fi
if [ "${#unexpected[@]}" -ne 0 ]; then
  echo "label check FAILED: uncited labels not in the note-only allowlist: ${unexpected[*]}" >&2
  exit 1
fi
echo "label check OK"

# 2. Compile each note twice in a temporary directory (no LaTeX intermediates
#    are written into the repository).
if ! command -v pdflatex >/dev/null 2>&1; then
  echo "pdflatex not found" >&2
  exit 1
fi
tmp=$(mktemp -d "${TMPDIR:-/tmp}/gausscode-note.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

build_note() {
  local stem="$1"
  cp "$DOCS/$stem.tex" "$tmp/"
  if ! (cd "$tmp" && pdflatex -interaction=nonstopmode -halt-on-error \
      "$stem.tex" > "$stem.first.log" 2>&1); then
    echo "$stem build FAILED (pdflatex pass 1):" >&2
    tail -n 60 "$tmp/$stem.first.log" >&2 || true
    exit 1
  fi
  if ! (cd "$tmp" && pdflatex -interaction=nonstopmode -halt-on-error \
      "$stem.tex" > "$stem.pdflatex.log" 2>&1); then
    echo "$stem build FAILED (pdflatex pass 2):" >&2
    tail -n 60 "$tmp/$stem.pdflatex.log" >&2 || true
    exit 1
  fi
  if grep -qE '^!|There were undefined references|Rerun to get cross-references right|Citation .* undefined' "$tmp/$stem.pdflatex.log"; then
    echo "$stem build FAILED:" >&2
    grep -nE '^!|undefined|Rerun' "$tmp/$stem.pdflatex.log" >&2 || true
    exit 1
  fi
  if [ ! -s "$tmp/$stem.pdf" ]; then
    echo "$stem build produced no PDF" >&2
    exit 1
  fi
  cp "$tmp/$stem.pdf" "$DOCS/$stem.pdf"
  grep -E 'Output written on' "$tmp/$stem.pdflatex.log" || true
  echo "updated docs/$stem.pdf"
}

build_note CG_FewBody
build_note physics
