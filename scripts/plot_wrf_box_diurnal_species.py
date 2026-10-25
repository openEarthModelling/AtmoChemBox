#!/usr/bin/env python
"""Figure: four-day diurnal box runs — one panel per species, six mechanisms overlaid.

Figure contract:
1. Core conclusion: with realistic day/night photolysis (TUV-x driven by pvlib
   solar positions), the six converted WRF-Chem mechanisms reproduce multi-day
   diurnal photochemistry — daytime OH peaks, NO/NO2 photostationary cycling,
   isoprene consumption, nightly radical collapse.
2. Evidence chain: each panel = one species; the six curves in it are six
   independent mechanism conversions (distinct lumping/rate-law families), so
   the inter-mechanism spread of each species is directly visible.
3. Archetype: quantitative grid (3 x 3), log y, night shading.
4. Backend: Python / matplotlib (saved preference). QA is vendored in-repo
   (scripts/figure_qa/) — no dependency outside this checkout.
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment + collision +
   glyph-floor QA.

Input: julia/output/<mech>/box_states_diurnal.csv (mol/m3, s) over 96 h.
Night bands: pvlib solar position at 40N/0E (the driver scenario), zenith > 90.
Output: julia/output/figure_wrf_box_diurnal_species.{pdf,svg,png} + QA artifacts.
"""

import csv
import math
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "figure_qa"))
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "julia", "output")
# One curve per mechanism; colorblind-safe Okabe-Ito palette.
MECHS = [
    ("nmhc9", "NMHC9", "#0072B2"),
    ("cbmz_bb", "CBMZ", "#E69F00"),
    ("racm", "RACM", "#009E73"),
    ("mozart_mosaic_4bin", "MOZART-4/MOSAIC-4bin", "#CC79A7"),
    ("mozart_mosaic_4bin_aq", "MOZART-4/MOSAIC-4bin aq", "#56B4E9"),
    ("saprc99_mosaic_4bin_vbs2", "SAPRC99-VBS", "#D55E00"),
]
NA = 6.02214076e17          # mol/m3 -> molec/cm3
AXIS_FLOOR = 1e-2           # molec/cm3: below this the signal is solver noise;
                            # masking (not clipping) also stops lines at the floor
                            # so path bboxes cannot sweep under neighbouring panels
PANELS = ["O3", "NO", "NO2", "OH", "HO2", "HCHO", "H2O2", "PAN", "ISOP"]
SPECIES_TOKENS = {"OH": ("OH", "HO"),        # RACM names hydroxyl HO
                  "HCHO": ("HCHO", "CH2O")}  # MOZART names formaldehyde CH2O
ISOP_TOKENS = ("ISOP", "ISOPRENE")   # the isoprene lumping differs per mechanism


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


def species_series(panel, mech_name):
    """(t, values) of `panel` for one mechanism, or None if it has no such species."""
    t, data = read_states(os.path.join(OUT, mech_name, "box_states_diurnal.csv"))
    tokens = SPECIES_TOKENS.get(panel, ISOP_TOKENS if panel == "ISOP" else (panel,))
    token = next((tk for tk in tokens if tk in data), None)
    if token is None:
        return None
    return t, [v if v >= AXIS_FLOOR else math.nan for v in data[token]]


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
        "xtick.labelsize": 7.5,    # 7 would push mathtext superscripts to 4.9 pt,
        "ytick.labelsize": 7.5,    # below the 5 pt journal glyph floor
    })

    bands = night_bands()

    fig, axes = plt.subplots(3, 3, figsize=(7.2, 6.2), sharex=True)
    for ax, panel in zip(axes.flat, PANELS):
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        lo, hi = math.inf, -math.inf
        for mech, label, color in MECHS:
            series = species_series(panel, mech)
            if series is None:
                continue
            t, vals = series
            ax.plot(t, vals, color=color, lw=0.9, label=label)
            finite = [v for v in vals if math.isfinite(v)]
            if finite:
                lo = min(lo, min(finite))
                hi = max(hi, max(finite))
        if hi <= lo:                       # species absent everywhere: keep the panel
            lo, hi = 1e-2, 1e0             # visibly empty rather than dropping it
        ax.set_yscale("log")
        ax.set_ylim(lo * 0.4, hi * 4.0)
        if hi / lo < 30.0:                 # a sub-decade span packs the minor ticks
            ax.minorticks_off()            # against the edges — drop them
        ax.set_xlim(0, 96)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(panel, loc="left", x=0.075, fontsize=8, pad=8)
        # Panel letter ABOVE the axes corner: outside any data line's reach.
        ax.text(-0.02, 1.03, chr(ord("a") + PANELS.index(panel)), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.005),
               fontsize=6.5, handlelength=1.6, columnspacing=1.0, labelspacing=0.35)

    fig.subplots_adjust(left=0.075, right=0.99, top=0.955, bottom=0.115,
                        wspace=0.26, hspace=0.42)
    require_matplotlib_panel_alignment(
        fig, json_out=os.path.join(OUT, "figure_wrf_box_diurnal_species.alignment.json"),
        overlay_svg=os.path.join(OUT, "figure_wrf_box_diurnal_species.alignment.svg"),
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    stem = os.path.join(OUT, "figure_wrf_box_diurnal_species")
    fig.savefig(f"{stem}.svg", bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(f"{stem}.png", dpi=600, bbox_inches="tight")
    print("wrote", stem + ".{pdf,svg,png}")


if __name__ == "__main__":
    main()
