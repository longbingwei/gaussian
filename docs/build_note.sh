#!/usr/bin/env bash
# Build docs/CG_FewBody.pdf cleanly in a temporary directory and check the
# [eq:...] label cross-references between the note and the C++/legacy code.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
DOCS="$ROOT/docs"

# 1. Equation label cross-check. Code comments cite CG_FewBody [eq:label].
# Missing labels are fatal; the documented note-only labels reserved for
# future EFT phases are reported; any other uncited label is fatal too.
allowed_note_only=" eq:cg-perturbation eq:derivative-contacts eq:gaussian-leg-regulator eq:ope-global-vector eq:ope-momentum eq:ope-schwinger eq:ope-source eq:sd-separable "
missing=0
while IFS= read -r label; do
  if ! grep -qF "\\label{$label}" "$DOCS/CG_FewBody.tex"; then
    echo "MISSING $label" >&2
    missing=1
  fi
done < <(grep -rhoE --include='*.cpp' --include='*.h' --include='*.py' \
  '\[eq:[A-Za-z0-9-]+\]' "$ROOT/cpp" "$ROOT/legacy/fewbody_cg" \
  "$ROOT/legacy/tests" | sort -u | tr -d '[]')

uncited=()
unexpected=()
while IFS= read -r label; do
  if ! grep -rqF --include='*.cpp' --include='*.h' --include='*.py' \
      "[$label]" "$ROOT/cpp" "$ROOT/legacy/fewbody_cg" \
      "$ROOT/legacy/tests"; then
    uncited+=("$label")
    if [[ "$allowed_note_only" != *" $label "* ]]; then
      unexpected+=("$label")
    fi
  fi
done < <(grep -oE '\\label\{eq:[A-Za-z0-9-]+\}' "$DOCS/CG_FewBody.tex" |
  sed 's/^\\label{\(.*\)}$/\1/' | sort -u)

if [ "$missing" -ne 0 ]; then
  echo "label check FAILED: dangling [eq:...] citations" >&2
  exit 1
fi
if [ "${#uncited[@]}" -ne 0 ]; then
  echo "note-only labels (not cited from code; reserved for future phases): ${uncited[*]}"
fi
if [ "${#unexpected[@]}" -ne 0 ]; then
  echo "label check FAILED: uncited labels not in the note-only allowlist: ${unexpected[*]}" >&2
  exit 1
fi
echo "label check OK"

# 2. Compile the note twice in a temporary directory (no LaTeX intermediates
#    are written into the repository).
if ! command -v pdflatex >/dev/null 2>&1; then
  echo "pdflatex not found" >&2
  exit 1
fi
tmp=$(mktemp -d "${TMPDIR:-/tmp}/gausscode-note.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
cp "$DOCS/CG_FewBody.tex" "$tmp/"
(
  cd "$tmp"
  pdflatex -interaction=nonstopmode -halt-on-error CG_FewBody.tex >/dev/null
  pdflatex -interaction=nonstopmode -halt-on-error CG_FewBody.tex \
    > pdflatex.log 2>&1
)
if grep -qE '^!|There were undefined references|Rerun to get cross-references right|Citation .* undefined' "$tmp/pdflatex.log"; then
  echo "note build FAILED:" >&2
  grep -nE '^!|undefined|Rerun' "$tmp/pdflatex.log" >&2 || true
  exit 1
fi
if [ ! -s "$tmp/CG_FewBody.pdf" ]; then
  echo "note build produced no PDF" >&2
  exit 1
fi
cp "$tmp/CG_FewBody.pdf" "$DOCS/CG_FewBody.pdf"
grep -E 'Output written on' "$tmp/pdflatex.log" || true
echo "updated docs/CG_FewBody.pdf"
