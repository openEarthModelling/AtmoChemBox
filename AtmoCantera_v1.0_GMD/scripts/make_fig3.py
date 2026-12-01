#!/usr/bin/env python3
"""Figure 3 (Chapman + NOx verification) from the stored simulation output.

    python scripts/make_fig3.py                 # raw output -> source data -> panels -> composite
    python scripts/make_fig3.py --skip-export   # from figures/source_data/ only
    python scripts/make_fig3.py --out DIR       # write to another directory (for comparisons)

Three steps, all of them the paper's original figure code:

  1. figures/export/make_figures.py    raw CSV tables -> per-panel source tables
                                       (figures/source_data/fig_4_*_data.csv)
  2. figures/fig_gen/fig_4_1 ... _4    source tables -> panels (a)-(d)
  3. figures/fig_gen/compose_fig4.py   panels -> 2x2 composite

The file and function names inside those modules keep the numbering of the
first draft (4.1-4.4); in the manuscript they are the panels of Figure 3.

Result: figures/Fig3.png, vector copies and the single panels in figures/images/.
"""
import argparse
import importlib
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent                                   # AtmoCantera_v1.0_GMD/
FIG_GEN = PAPER / "figures" / "fig_gen"
EXPORT = PAPER / "figures" / "export"
for folder in (str(FIG_GEN), str(EXPORT)):
    if folder not in sys.path:
        sys.path.insert(0, folder)

# draft name of each panel -> (manuscript panel, stem used for figures/images/)
PANELS = [
    ("fig_4_1_chapman_ss", "(a)", "Fig3a_chapman_steady_state"),
    ("fig_4_2_leighton", "(b)", "Fig3b_leighton_ratio"),
    ("fig_4_3_o3_diurnal", "(c)", "Fig3c_o3_diurnal"),
    ("fig_4_4_nox_diurnal", "(d)", "Fig3d_nox_diurnal"),
]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", default=str(PAPER / "data" / "stratospheric"),
                        help="Stratospheric simulation output (default: data/stratospheric)")
    parser.add_argument("--out", default=str(PAPER / "figures"),
                        help="Figure directory (default: figures/)")
    parser.add_argument("--skip-export", action="store_true",
                        help="Do not rebuild the source tables from the raw output")
    args = parser.parse_args(argv)

    out = Path(args.out)
    source = out / "source_data"
    images = out / "images"
    for folder in (out, source, images):
        folder.mkdir(parents=True, exist_ok=True)

    # 1. raw output -> source tables (the module's own 600-dpi renders are not used)
    if not args.skip_export:
        make_figures = importlib.import_module("make_figures")
        with tempfile.TemporaryDirectory() as scratch:
            for draft_name, _letter, _stem in PANELS:
                getattr(make_figures, draft_name)(data_dir=Path(args.data),
                                                  image_dir=Path(scratch),
                                                  source_dir=source)

    # 2. source tables -> panels
    data_io = importlib.import_module("data_io")
    data_io.SOURCE = source
    data_io.OUT = out
    for draft_name, _letter, _stem in PANELS:
        importlib.import_module(draft_name).make(out_dir=str(out))

    # 3. panels -> composite
    importlib.import_module("compose_fig4").make(out_dir=str(out))

    # tidy names: composite as Figure 3, panels and vector files under images/
    shutil.move(str(out / "fig_4_combined.png"), str(out / "Fig3.png"))
    for ext in ("pdf", "svg"):
        shutil.move(str(out / f"fig_4_combined.{ext}"), str(images / f"Fig3.{ext}"))
    for draft_name, _letter, stem in PANELS:
        for ext in ("png", "pdf", "svg"):
            shutil.move(str(out / f"{draft_name}.{ext}"), str(images / f"{stem}.{ext}"))
    print(f"Figure 3 -> {out / 'Fig3.png'}")
    return out


if __name__ == "__main__":
    main()
