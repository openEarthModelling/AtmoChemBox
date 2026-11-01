#!/usr/bin/env python
"""Figure: six converted WRF-Chem mechanisms simulated in ChemMechSim (Julia).

Figure contract (see the internal figure contract):
1. Core conclusion: six WRF-Chem KPP mechanisms, converted losslessly to Cantera
   YAML including six non-standard rate-law families and TUV-x photolysis input,
   simulate stably in the unmodified Julia ChemMechSim box model and reproduce
   physically consistent daytime photochemistry (OH steady state, isoprene
   oxidation, O3/NOx partitioning, H2O2/PAN formation).
2. Evidence chain: each panel = one mechanism (independent replication of the
   claim across distinct lumping/rate-law families: nmhc9 = TROE2/Dransfield +
   Christensen HO2+HO2; cbmz = peroxy matrix; racm = k46; mozart = Keff/NOx
   branching + usr-family; _aq variant = VBS yields; saprc = FALL + VBS bins).
3. Archetype: quantitative grid (2 x 3).
4. Backend: Python / matplotlib (saved user preference).
5. Export: 183 mm double-column width, 7 pt text floor, PDF (audit) + SVG + PNG.

Input: julia_runner/output/data/<mech>/box_states.csv (per-mechanism state trajectories,
concentrations in mol/m3, time in s).
Output: julia_runner/output/figs/png/figure_wrf_box.png (svg/pdf + QA artifacts in figs/artifacts/)
"""

import csv
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

# The figure-QA gate is vendored in this repository (tools/figure_qa/).
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "figure_qa"))
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "julia_runner", "output", "data")   # per-mech box_states*.csv
FIGS = os.path.join(HERE, "..", "julia_runner", "output", "figs")   # root: png/ + artifacts/
PNGS = os.path.join(FIGS, "png")        # raster figures (deliverable images)
ARTS = os.path.join(FIGS, "artifacts")  # svg/pdf + alignment QA + bias CSVs
os.makedirs(PNGS, exist_ok=True)
os.makedirs(ARTS, exist_ok=True)
MECHS = [
    ("nmhc9", "NMHC9 (matched-MPIC)"),
    ("cbmz_bb", "CBMZ"),
    ("racm", "RACM"),
    ("mozart_mosaic_4bin", "MOZART-4/ MOSAIC-4bin"),
    ("mozart_mosaic_4bin_aq", "MOZART-4/ MOSAIC-4bin aq"),
    ("saprc99_mosaic_4bin_vbs2", "SAPRC99- VBS"),
]
NA = 6.02214076e17          # mol/m3 -> molec/cm3
# Shared species set: (csv token, label, color). ISOP family resolves per mechanism.
SPECIES = [
    ("O3",    "O3",    "#264653"),
    ("NO",    "NO",    "#e76f51"),
    ("NO2",   "NO2",   "#e9c46a"),
    ("OH",    "OH",    "#2a9d8f"),
    ("HO2",   "HO2",   "#8ab17d"),
    ("HCHO",  "HCHO",  "#6d597a"),
    ("H2O2",  "H2O2",  "#b56576"),
    ("PAN",   "PAN",   "#457b9d"),
]
ISOP_TOKENS = ("ISOP", "ISOPRENE")
# RACM names the isoprene PARENT ISO — its ISOP is the peroxy adduct, so the
# token loop below must not pick ISOP for racm
ISOP_PARENT = {"racm": "ISO"}
ISOP_LABEL = "ISOP"
ISOP_COLOR = "#7f5539"


def read_states(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    names = rows[0][1:]
    t = [float(r[0]) / 3600.0 for r in rows[1:]]
    # names[k] pairs with field k+1 (field 0 is t_s); skip the trailing
    # empty name left by the CSV's trailing comma
    data = {n: [float(row[i]) * NA for row in rows[1:]]
            for i, n in enumerate(names, start=1) if n}
    return t, data


def main():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7.5,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "legend.frameon": False,
        "ytick.labelsize": 8,
    })

    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.6), sharex=True)
    handles = {}
    for ax, (mech, title) in zip(axes.flat, MECHS):
        t, data = read_states(os.path.join(DATA, mech, "box_states.csv"))
        import math
        AXIS_FLOOR = 1e-2   # stop lines at the axis floor: below-floor segments would
                            # extend the PDF path bbox under the panel below
        def _clean(series):
            return [v if v >= AXIS_FLOOR else math.nan for v in series]
        for token, label, color in SPECIES:
            if token in data:
                h, = ax.plot(t, _clean(data[token]), color=color, lw=1.0, label=label)
                handles[label] = h
        for token in ((ISOP_PARENT.get(mech),) if mech in ISOP_PARENT else ISOP_TOKENS):
            if token is not None and token in data:
                h, = ax.plot(t, _clean(data[token]), color=ISOP_COLOR, lw=1.2, ls="--",
                             label=ISOP_LABEL)
                handles[ISOP_LABEL] = h
                break
        ax.set_yscale("log")
        ax.set_ylim(1e-2, 3e14)
        ax.set_title(title, fontsize=7, loc="left", pad=9)
        ax.text(0.02, 0.96, chr(ord("a") + MECHS.index((mech, title))), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="top")

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")
    axes[0, 0].set_yticks([1e0, 1e4, 1e8, 1e12])
    axes[0, 0].set_yticklabels(["10$^0$", "10$^4$", "10$^8$", "10$^{12}$"])

    order = ["O3", "NO", "NO2", "OH", "HO2", "HCHO", "H2O2", "PAN", ISOP_LABEL]
    fig.legend([handles[k] for k in order if k in handles],
               [k for k in order if k in handles],
               ncol=9, loc="lower center", bbox_to_anchor=(0.5, -0.015),
               fontsize=6.5, columnspacing=1.2, handlelength=1.6)

    fig.subplots_adjust(left=0.075, right=0.99, top=0.875, bottom=0.17,
                        wspace=0.24, hspace=0.62)
    require_matplotlib_panel_alignment(
        fig, json_out=os.path.join(ARTS, "figure_wrf_box.alignment.json"),
        overlay_svg=os.path.join(ARTS, "figure_wrf_box.alignment.svg"),
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    stem = os.path.join(ARTS, "figure_wrf_box")
    fig.savefig(f"{stem}.svg", bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(os.path.join(PNGS, os.path.basename(stem) + ".png"),
                dpi=600, bbox_inches="tight")
    print("wrote", stem + ".{pdf,svg,png}")


if __name__ == "__main__":
    main()
