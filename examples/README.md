# Reference data

Committed reference rows produced by the CLI (`python -m fewbody_cg`).
Rows use the package defaults unless a flag is shown. Regenerate any
file into a temporary directory and compare as described in
`../docs/testing.md`; do not hand-edit the CSV files.

## Files

| file | rows | runs |
|---|---|---|
| `deuteron.csv` | 6 | three default forces (spin-local gives two channels) and two calibrated local Gaussians |
| `charge_radii.csv` | 6 | 3H and 4He for the three default forces |
| `a6_convergence.csv` | 36 | trapped A=6 at 412, 902 and 1102 shapes, 6 traps, 2 levels |

## Commands

Deuteron (`deuteron.csv`): the header comes from the first run; the
data rows are the five runs in order.

    python -m fewbody_cg deuteron --csv deuteron.csv
    python -m fewbody_cg deuteron --force local --csv d2.csv
    python -m fewbody_cg deuteron --force spin-local --csv d3.csv
    python -m fewbody_cg deuteron --force local --range 2.06472 --strength -42.28376 --csv d4.csv
    python -m fewbody_cg deuteron --force local --range 1.6537 --strength -60.35 --csv d5.csv
    tail -q -n +2 deuteron.csv d2.csv d3.csv d4.csv d5.csv >> deuteron.csv

Charge radii (`charge_radii.csv`): six runs, in order.

    python -m fewbody_cg triton
    python -m fewbody_cg alpha
    python -m fewbody_cg triton --force local
    python -m fewbody_cg alpha --force local
    python -m fewbody_cg triton --force spin-local
    python -m fewbody_cg alpha --force spin-local

A=6 convergence (`a6_convergence.csv`): three scans at 412 (default
basis), 902 and 1102 shapes over the same six traps.

    python -m fewbody_cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2
    python -m fewbody_cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 400
    python -m fewbody_cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 600

Each `--csv` run writes the same columns plus the header; keep the
first header and drop the repeated headers when concatenating.
