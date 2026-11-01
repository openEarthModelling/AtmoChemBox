#!/usr/bin/env python
"""Figure: four-day diurnal box runs of the six converted WRF-Chem mechanisms.

Figure contract:
1. Core conclusion: with realistic day/night photolysis (TUV-x driven by pvlib
   solar positions), the converted mechanisms reproduce multi-day diurnal
   photochemical cycles — daytime OH peaks, NO/NO2 photostationary cycling,
   isoprene consumption, and nightly radical collapse.
2. Evidence chain: each panel = one mechanism (independent replication across
   lumping/rate-law families).
3. Archetype: quantitative grid (2 x 3) with night shading.
4. Backend: Python / matplotlib (saved preference).
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment + collision +
   glyph-floor QA.

Input: julia_runner/output/data/<mech>/box_states_diurnal.csv (mol/m3, s) over 96 h.
Night bands: pvlib solar position at 40N/0E (the driver scenario), zenith > 90.
Output: julia_runner/output/figs/png/figure_wrf_box_diurnal.png (svg/pdf + QA artifacts in figs/artifacts/)
"""

import argparse
import csv
import math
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
# Shared species set with visible diurnal structure; each label resolves per
# mechanism through julia_runner/data/species_crosswalk.csv (RACM hydroxyl is HO, cb05
# formaldehyde form, the isoprene PARENT is the family column — RACM ISO,
# SAPRC ISOPRENE — never RACM's ISOP peroxy adduct).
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
ISOP_LABEL = "ISOP"
ISOP_COLOR = "#7f5539"


def _load_crosswalk():
    """{(mech, concept): species name} from the generated CSV (YAML case —
    the box CSV header keeps the mechanism's own species casing)."""
    with open(os.path.join(HERE, "..", "julia_runner", "data", "species_crosswalk.csv")) as f:
        return {(mech, concept): species
                for concept, mech, species in csv.reader(f)
                if concept != "concept"}


XWALK = _load_crosswalk()

# —— night bands from pvlib (the same solar geometry the driver scenario uses) ——
def night_bands(lat=40.0, lon=0.0, days=4.0, start="2026-07-01"):
    import datetime as dt

    import pandas as pd
    import pvlib
    t0 = dt.datetime.fromisoformat(start + "T00:00:00+00:00")
    times = pd.date_range(t0, periods=int(days * 24 * 12) + 1, freq="5min")
    sp = pvlib.solarposition.get_solarposition(times, lat, lon)
    zen = sp["apparent_zenith"].values
    hours = [(t - t0).total_seconds() / 3600.0 for t in times]
    bands = []
    in_night = False
    for h, z in zip(hours, zen):
        night = z > 90.0
        if night and not in_night:
            h0 = h
            in_night = True
        elif not night and in_night:
            bands.append((h0, h))
            in_night = False
    if in_night:
        bands.append((h0, days * 24.0))
    return bands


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
    # --linear companion: same grid, LINEAR y axes auto-ranged per panel (the
    # house rule pairs every log figure with a linear view; in linear the NaN
    # axis-floor mask becomes a solver-undershoot clip at zero)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--linear", action="store_true",
                    help="companion variant with linear y axes")
    args = ap.parse_args()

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

    bands = night_bands()

    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.8), sharex=True)
    handles = {}
    for ax, (mech, title) in zip(axes.flat, MECHS):
        t, data = read_states(os.path.join(DATA, mech, "box_states_diurnal.csv"))

        def _clean(series, linear=args.linear):
            if linear:
                return [max(v, 0.0) for v in series]
            return [v if v >= 1e-2 else math.nan for v in series]

        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        for label, concept, color in SPECIES:
            token = XWALK.get((mech, concept))
            if token is not None and token in data:
                h, = ax.plot(t, _clean(data[token]), color=color, lw=0.9, label=label)
                handles[label] = h
        token = XWALK.get((mech, "ISOP_PARENT"))
        if token is not None and token in data:
            h, = ax.plot(t, _clean(data[token]), color=ISOP_COLOR, lw=1.1, ls="--",
                         label=ISOP_LABEL)
            handles[ISOP_LABEL] = h
        if args.linear:
            ax.set_ylim(0, None)   # auto top per panel (sharey is x-only)
        else:
            ax.set_yscale("log")
            ax.set_ylim(1e-2, 3e14)
        ax.set_xlim(0, 96)
        ax.set_xticks([0, 12, 24, 36, 48, 60, 72, 84, 96])
        ax.set_title(title, fontsize=7, loc="left", pad=9)
        ax.text(0.02, 0.96, chr(ord("a") + MECHS.index((mech, title))), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="top",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.5))

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")

    order = ["O3", "NO", "NO2", "OH", "HO2", "HCHO", "H2O2", "PAN", ISOP_LABEL]
    fig.legend([handles[k] for k in order if k in handles],
               [k for k in order if k in handles],
               ncol=9, loc="lower center", bbox_to_anchor=(0.5, -0.015),
               fontsize=6.5, columnspacing=1.2, handlelength=1.6)

    fig.subplots_adjust(left=0.075, right=0.99, top=0.945, bottom=0.175,
                        wspace=0.24, hspace=0.30)
    stem = os.path.join(
        ARTS, "figure_wrf_box_diurnal" + ("_linear" if args.linear else ""))
    require_matplotlib_panel_alignment(
        fig, json_out=stem + ".alignment.json",
        overlay_svg=stem + ".alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    fig.savefig(f"{stem}.svg", bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(os.path.join(PNGS, os.path.basename(stem) + ".png"),
                dpi=600, bbox_inches="tight")
    print("wrote", stem + ".{pdf,svg,png}")


if __name__ == "__main__":
    main()
