# AtmoCantera v1.0 — results of the GMD paper

This directory holds the simulation data, the figures and the reproduction
entry point of the paper *AtmoCantera v1.0: A Flexible Atmospheric Chemical
Kinetics Simulator Based on Cantera*. The code that produces the data is in
`kpp_cantera_converter/` and `cantera_runner/`.

```
paper_v1.0/
├── reproduce.sh          the single entry point (commands below)
├── requirements.txt      the Python environment the results were verified in, exact versions
├── data/                 archived simulation output of the figures
│   └── MANIFEST.tsv      size and SHA-256 of every archived file
├── figures/              Fig1–5.png as in the manuscript
│   ├── images/           vector versions of Figures 3–5 and the PNG panels of Figure 3
│   └── source_data/      the numbers behind the figures
├── figures/fig_gen/      the figure code (figures/export/: Figure 3 source-data export)
└── scripts/              make_fig3.py, make_figures.sh, compare_figures.py,
                         paper_numbers.py, archive.py
```

The [Chapman + NOx](../cantera_runner/examples/small_strato/) and
[FIXCIT](../cantera_runner/examples/fixcit/) examples own their inputs and
run scripts. `reproduce.sh` runs those examples and compares the results
with the paper archive.

## Quick start

```bash
# 1. environment (Cantera wheels include CVODE; nothing to compile)
uv venv --python 3.11 .venv
uv pip install -r paper_v1.0/requirements.txt

# 2. the numbers quoted in the paper, recomputed from the archived data (5 s)
bash paper_v1.0/reproduce.sh numbers

# 3. Figures 3-5 and their source tables from the archived data (1–2 min),
#    then a comparison with the archived files (fetches the chamber
#    observations on first use)
bash paper_v1.0/reproduce.sh figures

# 4. everything from the inputs: both simulations, the figures, and a
#    comparison of every file with data/ (about 20 min on one core)
bash paper_v1.0/reproduce.sh all
```

| Command | What it does | Needs | Time |
|---|---|---|---|
| `reproduce.sh numbers` | prints every number quoted in the paper next to the value recomputed from `data/` | pandas, numpy | 5 s |
| `reproduce.sh check` | verifies `data/` against `data/MANIFEST.tsv` (size and SHA-256) | – | 5 s |
| `reproduce.sh tests` | regression tests of the runtime (`cantera_runner/tests`) and of the figure code | pytest; lark and sympy for the one test that runs the converter | 10 s |
| `reproduce.sh figures` | Figures 3–5 and their source tables from `data/`, into `regenerated/figures/`, then the comparison with `figures/` | matplotlib; `dot` and `rsvg-convert` for Figure 5 | 1–2 min |
| `reproduce.sh all` | reruns both cases from their inputs, redraws the figures from the rerun, compares every file with `data/` and the figures with `figures/` | Cantera | 20 min |
| `reproduce.sh sensitivity` | the two sensitivity runs quoted in Sects. 3.1 and 3.3.3, then the comparison with `data/` | Cantera | 18 min |
| `reproduce.sh input` | checks the SHA-256 of the observation table of the chamber experiment, `cantera_runner/examples/fixcit/data/d789025_wide.csv`, and rebuilds it from the archive of Brune et al. (2024) if it is missing or changed | internet, the first time and for a rebuild | 5 s |

`numbers`, `check` and `tests` need nothing but the repository. The other
commands read the observation table of the chamber experiment, which is
third-party data and not part of the repository: they fetch it from its
source the first time, so they need internet once. `reproduce.sh input`
does that step on its own.

`reproduce.sh` prints the interpreter it uses: the second argument or
`$PYTHON` if given, else the first of `python`, `.venv/bin/python` in the
repository root and `python3` that has pandas and numpy — so an environment
created as above is found without activating it. Examples:

```bash
bash paper_v1.0/reproduce.sh all /path/to/python
srun -n 1 -c 1 --mem=8G bash paper_v1.0/reproduce.sh all     # on a Slurm cluster
```

Figure 5 is drawn by Graphviz and needs two system executables, `dot` and
`rsvg-convert`: `apt-get install graphviz librsvg2-bin` on Debian or Ubuntu,
`brew install graphviz librsvg` on macOS.

Reruns never write into `data/` or `figures/`: simulation output goes to the
`output/` directories of the examples and to `regenerated/`.

## Verified environment

The reference runs used Python 3.12, Cantera 3.2.0, numpy 2.4.0, pandas
2.3.3, scipy 1.16.3 and matplotlib 3.10.8. See the retained
`run_manifest.json` files for settings and versions. The reproduction
environment is pinned in `requirements.txt`.

The checks compare numbers as well as bytes. Two values in a
table agree when they differ by at most 10⁻⁶ of the larger value and of the
largest value of their column. Concentrations below 2.5 × 10⁵ molec cm⁻³
(0.01 ppt) are not judged: the solver integrates with an absolute tolerance
of 10⁻¹⁵, about 2.5 × 10⁴ molec cm⁻³, so such a value is round-off of the
integrator. The same holds for the rate of progress of a reaction whose
reactant stays below that level. Run manifests must agree in their
settings; other software versions are reported. The same packages with
version ranges instead of pins, for using the runtime with other versions,
are in `cantera_runner/requirements.txt`.

## Figures

| Figure | File | Source data | Produced by |
|---|---|---|---|
| 1, 2 | `figures/Fig1.png`, `Fig2.png` | – | schematic diagrams (no script) |
| 3 a–d | `figures/Fig3.png` | `figures/source_data/fig_4_{1,2,3,4}_*_data.csv` ← `data/stratospheric/` | `figures/export/make_figures.py`, then `figures/fig_gen/fig_4_*.py` and `compose_fig4.py` (`scripts/make_fig3.py` runs the three steps) |
| 4 | `figures/Fig4.png` | `figures/source_data/Fig4_source.csv` ← `data/fixcit/output/selected_species_concentrations.csv` and the observations | `cantera_runner/examples/fixcit/src/paper_figure4.py` |
| 5 | `figures/Fig5.png` | `figures/source_data/fig_6_flux_graph_data.csv` (from `all_reaction_rates.csv` in a fresh run) | `figures/fig_gen/fig_6_flux_graph.py` (Graphviz) |

`figures/images/` holds the single panels of Figure 3 with vector copies and
the vector versions of Figures 3–5.

The figure code keeps the numbering of the first draft in its file names:
`fig_4_1` … `fig_4_4` are the panels (a)–(d) of Figure 3 and `fig_6` is
Figure 5.

`reproduce.sh figures` ends with a comparison of the redrawn files with the
archived ones (`scripts/compare_figures.py`); its exit status follows the
source tables and the Graphviz source of Figure 5. Images are reported in
three classes: byte-identical; the same picture with other file metadata
(a PNG stores the version of the program that wrote it); a different
picture. In the environment above the source tables hold the same numbers,
Figure 5 is byte-identical, and Figures 3 and 4, which matplotlib draws,
come out as the same picture with sub-pixel rendering differences (the
manuscript PNGs were rendered with matplotlib 3.10.8): about 7 % of the
pixels of Figure 4 differ.

One file is not reproduced as it is in the manuscript: the composite
`Fig3.png`. The manuscript's PNG is about 5 % smaller in canvas than the
composite that `compose_fig4.py` writes, and no version of the script that
gives the manuscript's spacing is preserved. The script composes the same
four panels.

## Data

`data/MANIFEST.tsv` lists every file with its size and the SHA-256 of its
content. All concentrations are in molec cm⁻³, times in seconds.

### `data/stratospheric/` — Chapman + NOx verification (Sect. 3.2, Figure 3)

Output of `bash cantera_runner/examples/small_strato/run_all.sh`. The inputs
are the KPP files and the converted mechanism in `cantera_runner/examples/small_strato/`.

The archive retains the combined Chapman ensemble table, the full
diurnal species and environment tables used by Figure 3, and the
constant-light and diurnal run manifests.

### `data/fixcit/` — FIXCIT chamber experiment (Sect. 3.3, Figures 4–5)

`output/` retains the selected species time series for Figure 4, the peak
table and the run manifest. The sensitivity directories retain peak
tables and manifests for the 10 s and 60 s runs without dilution.

`bash paper_v1.0/reproduce.sh figures` draws Figure 5 from its published
edge table. `bash paper_v1.0/reproduce.sh all` runs both simulations,
recomputes the edge table from the new rate output, and compares the
retained data and figures with the archive. The full species and
reaction-rate tables are generated under the FIXCIT example's
`output/` directory.

### Inputs

The repository includes the chamber mechanism
`cantera_runner/examples/fixcit/mcm_isoprene_ch3ono_chamber.yaml`. Run
`bash paper_v1.0/reproduce.sh input` to prepare the local observation table
`cantera_runner/examples/fixcit/data/d789025_wide.csv` from the model-input
archive of Brune et al. (2024) on Penn State Data Commons
(https://doi.org/10.26208/1HV3-4S20); its origin and the way to rebuild it
are described in `cantera_runner/examples/fixcit/data/README.md`.
