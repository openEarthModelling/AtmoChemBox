#!/usr/bin/env python
"""Figure: all thirty converted WRF-Chem mechanisms simulated in ChemMechSim.

Extends the six-panel figure contract (plot_wrf_box.py) to the full conversion
campaign: every WRF-Chem KPP mechanism converted in this repository (30/30,
family-grouped 6x5 grid) simulates stably in the unmodified Julia ChemMechSim
box model under the identical frozen-noon urban scenario and reproduces
physically consistent photochemistry across lumping/rate-law families.

Family rows: 1 CBM (NMHC9/CBM-IV/CBMZ/CB05), 2 RADM2/RACM core, 3 RACM
sorg/SOA-VBS extensions, 4 CRI + MOZART gas-phase, 5 MOSAIC/SAPRC/GOCART.

Species-name resolution is case-insensitive with per-family aliases: OH/HO,
HCHO/CH2O/FORM (MOZART uses CH2O, cb05 lowercase form), ISOP/ISOPRENE/ISO/C5H8
(RACM ISO, CRI C5H8, SAPRC ISOPRENE, cb05 lowercase isop).

Input: julia_runner/output/data/<mech>/box_states.csv (2-day frozen-noon trajectories,
concentrations in mol/m3, time in s).
Output: julia_runner/output/figs/png/figure_wrf_box_all.png (svg/pdf + QA artifacts in figs/artifacts/)
Companion: `--linear` re-renders the same grid with LINEAR y axes
(figure_wrf_box_all_linear.*) — log shows the dynamic range across nine
species (radical troughs stay readable), linear shows the absolute O3/HCHO
magnitudes and the inter-family amplitude spread. In linear the NaN
axis-floor mask is replaced by a solver-undershoot clip at zero.
"""

import argparse
import csv
import math
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "figure_qa"))
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "julia_runner", "output", "data")   # per-mech box_states*.csv
FIGS = os.path.join(HERE, "..", "julia_runner", "output", "figs")   # root: png/ + artifacts/
PNGS = os.path.join(FIGS, "png")        # raster figures (deliverable images)
ARTS = os.path.join(FIGS, "artifacts")  # svg/pdf + alignment QA + bias CSVs
os.makedirs(PNGS, exist_ok=True)
os.makedirs(ARTS, exist_ok=True)

# (mech, short title), family-grouped into 5 rows of 6
MECHS = [
    ("nmhc9", "NMHC9"), ("cbm4", "CBM-IV"),
    ("cbmz_bb", "CBMZ (bb)"), ("cbmz_mosaic", "CBMZ/ MOSAIC"),
    ("cb05_sorg_aq", "CB05/ SORG-AQ"), ("cb05_sorg_vbs_aq", "CB05/ SORG-VBS-AQ"),
    ("radm2", "RADM2"), ("radm2sorg", "RADM2/ SORG"),
    ("racm", "RACM"), ("racm_mim", "RACM/ MIM2"),
    ("racmpm", "RACM/ PM"), ("racmsorg", "RACM/ SORG"),
    ("racmsorg_aqchem", "RACM/ SORG-AQ"), ("racm_esrlsorg", "RACM/ ESRLSORG"),
    ("racm_esrlsorg_aqchem", "RACM/ ESRLSORG-AQ"), ("racm_soa_vbs", "RACM/ SOA-VBS"),
    ("racm_soa_vbs_aqchem", "RACM/ SOA-VBS-AQ"), ("racm_soa_vbs_het", "RACM/ SOA-VBS-het"),
    ("crimech", "CRI/ RACM2"), ("cri_mosaic_4bin_aq", "CRI/ MOSAIC-4bin"),
    ("cri_mosaic_8bin_aq", "CRI/ MOSAIC-8bin"), ("mozart", "MOZART-4"),
    ("mozcart", "MOZCART"), ("t1_mozcart", "T1-MOZCART"),
    ("mozart_mosaic_4bin", "MOZART-4/ MOSAIC"), ("mozart_mosaic_4bin_aq", "MOZART-4/ MOSAIC aq"),
    ("saprc99", "SAPRC99"), ("saprc99_mosaic_4bin_vbs2", "SAPRC99- VBS"),
    ("saprc99_mosaic_8bin_vbs2_aq", "SAPRC99- VBS aq"), ("gocartracm", "GOCART/ RACM"),
]
NA = 6.02214076e17          # mol/m3 -> molec/cm3
# (label, crosswalk concept, color); the concept resolves per mechanism via
# julia_runner/data/species_crosswalk.csv (single source of truth for species aliases —
# RACM hydroxyl HO, mozart formaldehyde CH2O, cb05 form, the family-specific
# isoprene PARENT: RACM ISO / CRI C5H8 / SAPRC ISOPRENE; RACM's ISOP is the
# peroxy adduct and must not be plotted as the parent).
SPECIES = [
    ("O3",   "O3",    "#264653"),
    ("NO",   "NO",    "#e76f51"),
    ("NO2",  "NO2",   "#e9c46a"),
    ("OH",   "OH",    "#2a9d8f"),
    ("HO2",  "HO2",   "#8ab17d"),
    ("HCHO", "HCHO",  "#6d597a"),
    ("H2O2", "H2O2",  "#b56576"),
    ("PAN",  "PAN",   "#457b9d"),
    ("ISOP", "ISOP_PARENT", "#7f5539"),
]


def _load_crosswalk():
    """{(mech, concept): lower-case species token} from the generated CSV."""
    with open(os.path.join(HERE, "..", "julia_runner", "data", "species_crosswalk.csv")) as f:
        return {(mech, concept): species.lower()
                for concept, mech, species in csv.reader(f)
                if concept != "concept"}


XWALK = _load_crosswalk()
AXIS_FLOOR = 1e-2   # stop lines at the axis floor: below-floor segments would
                    # extend the PDF path bbox under the panel below


def read_states(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    t = [float(r[0]) / 3600.0 for r in rows[1:]]
    data = {}
    for i, raw in enumerate(rows[0][1:], start=1):
        if raw.strip():
            data[raw.strip().lower()] = [float(row[i]) * NA for row in rows[1:]]
    return t, data


def _clean(series, linear=False):
    if linear:   # clip solver undershoot only; night trace renders as zero
        return [max(v, 0.0) for v in series]
    return [v if v >= AXIS_FLOOR else math.nan for v in series]


def _panel_letter(i):
    return chr(ord("a") + i) if i < 26 else chr(ord("a") + i - 26) * 2


def main():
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

    fig, axes = plt.subplots(5, 6, figsize=(7.2, 6.3), sharex=True, sharey=True)
    handles = {}
    for i, (ax, (mech, title)) in enumerate(zip(axes.flat, MECHS)):
        t, data = read_states(os.path.join(DATA, mech, "box_states.csv"))
        for label, concept, color in SPECIES:
            token = XWALK.get((mech, concept))
            if token is not None and token in data:
                series = data[token]
                h, = ax.plot(t, _clean(series, linear=args.linear), color=color,
                             lw=1.2 if label == "ISOP" else 1.0,
                             ls="--" if label == "ISOP" else "-", label=label)
                handles.setdefault(label, h)
        if args.linear:
            ax.set_ylim(0.0, 2.2e12)   # plotted-species max: O3 2.02e12
        else:
            ax.set_yscale("log")
            ax.set_ylim(1e-2, 3e14)
        ax.set_title(title, fontsize=7, loc="left", pad=12)
        # bold letter stacked above the axes top-left: inside-panel letters would
        # reach down into the O3/ISOP band (8 pt letter over a 44 pt panel)
        ax.text(0.0, 1.012, _panel_letter(i), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom")
        row, col = divmod(i, 6)
        ax.tick_params(labelleft=(col == 0), labelbottom=(row == 4))

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    # panels are ~44 pt tall: the long "Concentration (...)" label would spill
    # into neighbouring rows, so left columns carry the compact unit only
    for ax in axes[:, 0]:
        ax.set_ylabel("molec cm$^{-3}$")
    axes[0, 0].set_yticks(
        [0.0, 1e12, 2e12] if args.linear else [1e0, 1e4, 1e8, 1e12])
    axes[0, 0].set_yticklabels(
        ["0", "10$^{12}$", "2$\\times$10$^{12}$"] if args.linear
        else ["10$^0$", "10$^4$", "10$^8$", "10$^{12}$"])

    order = [label for label, _, _ in SPECIES]
    fig.legend([handles[k] for k in order], order,
               ncol=9, loc="lower center", bbox_to_anchor=(0.5, -0.005),
               fontsize=6.5, columnspacing=1.2, handlelength=1.6)

    fig.subplots_adjust(left=0.075, right=0.99, top=0.925, bottom=0.085,
                        wspace=0.22, hspace=0.95)
    stem = os.path.join(ARTS, "figure_wrf_box_all" + ("_linear" if args.linear else ""))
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
