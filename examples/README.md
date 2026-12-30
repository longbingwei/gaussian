# Reference data

Committed job-file smoke examples for A=2–6 live in
[`jobs/`](jobs/README.md); they are legacy cgv1 dense jobs and run via
`build/legacy/gausscode job` in the opt-in legacy build. Committed
force-set tiers (`set0`/`set1`/`set2`, all A=2–6), realistic bases and
A=2/A=3/A=4 L=0/L=1/L=2 example jobs live in
[`force-sets/`](force-sets/README.md); the Set-0 `profile = core` examples
use the default `build/gausscode`, while Set-1/Set-2 and cgv2 examples
need the legacy build.

External benchmark specifications and companion archives prepared by
external sources live in [`benchmarks/`](benchmarks/); the optional benchmark
reproduction tests are described in [`../docs/testing.md`](../docs/testing.md).

Committed reference rows produced by the legacy Python CLI
(`python -m fewbody_cg`, run from `legacy/` or with `PYTHONPATH=legacy`).
Rows use the package defaults unless a flag is shown. They are shared
reference data: the legacy checker compares them with the legacy CLI and
the legacy `TestCli` (opt-in build) compares the native solver with them. Do not
hand-edit the CSV files; check or regenerate them with
`../legacy/scripts/check_examples.py` (see `../docs/testing.md`). Every
run writes its own file; the data rows are concatenated afterwards in the
listed order under the first header, so no command reads and appends to
the same file.

## Files

| file | rows | runs |
|---|---|---|
| `deuteron.csv` | 6 | three default forces (spin-local gives two channels) and two calibrated local Gaussians |
| `charge_radii.csv` | 6 | 3H and 4He for the three default forces |
| `a6_convergence.csv` | 36 | trapped A=6 at 412, 902 and 1102 shapes, 6 traps, 2 levels |

## Commands

Commands below assume they are run from `legacy/` (or with
`PYTHONPATH=legacy` from elsewhere) and write temporary run files.

Deuteron (`deuteron.csv`): five runs, combined in order.

    python -m fewbody_cg deuteron --csv deuteron_1.csv
    python -m fewbody_cg deuteron --force local --csv deuteron_2.csv
    python -m fewbody_cg deuteron --force spin-local --csv deuteron_3.csv
    python -m fewbody_cg deuteron --force local --range 2.06472 --strength -42.28376 --csv deuteron_4.csv
    python -m fewbody_cg deuteron --force local --range 1.6537 --strength -60.35 --csv deuteron_5.csv
    head -1 deuteron_1.csv > deuteron.csv
    tail -q -n +2 deuteron_1.csv deuteron_2.csv deuteron_3.csv deuteron_4.csv deuteron_5.csv >> deuteron.csv

Charge radii (`charge_radii.csv`): six runs, combined in order.

    python -m fewbody_cg triton --csv charge_radii_1.csv
    python -m fewbody_cg alpha --csv charge_radii_2.csv
    python -m fewbody_cg triton --force local --csv charge_radii_3.csv
    python -m fewbody_cg alpha --force local --csv charge_radii_4.csv
    python -m fewbody_cg triton --force spin-local --csv charge_radii_5.csv
    python -m fewbody_cg alpha --force spin-local --csv charge_radii_6.csv
    head -1 charge_radii_1.csv > charge_radii.csv
    tail -q -n +2 charge_radii_1.csv charge_radii_2.csv charge_radii_3.csv charge_radii_4.csv charge_radii_5.csv charge_radii_6.csv >> charge_radii.csv

A=6 convergence (`a6_convergence.csv`): three scans at 412 (default
basis), 902 and 1102 shapes over the same six traps, combined in order.

    python -m fewbody_cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --csv a6_convergence_1.csv
    python -m fewbody_cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 400 --csv a6_convergence_2.csv
    python -m fewbody_cg a6 --omega0 0.25 0.5 1 2 4 8 --levels 2 --core-shapes 10 --relative-widths 7 --compact-shapes 600 --csv a6_convergence_3.csv
    head -1 a6_convergence_1.csv > a6_convergence.csv
    tail -q -n +2 a6_convergence_1.csv a6_convergence_2.csv a6_convergence_3.csv >> a6_convergence.csv

Each `--csv` run writes the full header; keep the first header and drop
the repeated headers when concatenating. `legacy/scripts/check_examples.py`
runs all fourteen commands into a temporary directory and compares the
result with the committed files.
