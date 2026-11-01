#!/usr/bin/env python
"""Figure: four-day diurnal box runs — one panel per species, 30 mechanisms overlaid with three reference traces on top: MCM v3.3.1 isoprene, GEOS-Chem v14.5 fullchem gas-only, and the same GEOS-Chem run with its 62 gc-het-uptake rows (all TUV-x hosted).

Figure contract:
1. Core conclusion: with realistic day/night photolysis (TUV-x driven by pvlib
   solar positions), all thirty converted WRF-Chem mechanisms reproduce
   multi-day diurnal photochemistry — daytime OH peaks, NO/NO2 photostationary
   cycling, isoprene consumption, nightly radical collapse — and the
   inter-family spread of every species stays within the band expected from
   mechanism lumping differences.
2. Evidence chain: each panel = one species; the 30 curves in it are the 30
   independent mechanism conversions grouped into six lumping/rate-law
   families (one Okabe-Ito colour per family), so the inter-mechanism spread
   is directly visible as the family band.
3. Archetype: quantitative grid (3 x 3), log y, night shading.
4. Backend: Python / matplotlib (saved preference). QA is vendored in-repo
   (tools/figure_qa/) — no dependency outside this checkout.
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment + collision +
   glyph-floor QA.

Every panel resolves its species per mechanism through julia_runner/data/species_crosswalk.csv
(the generated single-source-of-truth alias table): RACM hydroxyl is HO, mozart
formaldehyde CH2O and cb05's form, and the isoprene PARENT is the family column
(RACM ISO — ISOP in racm.spc is its peroxy adduct and must not be conflated —
CRI C5H8, SAPRC ISOPRENE). Regenerate the CSV with
scripts/gen_species_crosswalk.py after re-converting the mechanisms.

Input: julia_runner/output/data/<mech>/box_states_diurnal.csv (mol/m3, s) over 96 h.
Night bands: pvlib solar position at 40N/0E (the driver scenario), zenith > 90.
Output: julia_runner/output/figs/png/figure_wrf_box_diurnal_species.png (svg/pdf + QA artifacts in figs/artifacts/)

Companion: `--linear` re-renders the same grid with LINEAR y axes
(figure_wrf_box_diurnal_species_linear.*). The two views are complementary —
log shows the dynamic range (night collapse stays readable), linear shows the
absolute daytime magnitudes and inter-family amplitude spread; in linear the
night trace sits on the zero line, which is the honest picture. The floor
clip and log-space smoothing are log-rendering devices only and are skipped.
"""

import argparse
import csv
import math
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "figure_qa"))
from audit_panel_alignment import require_matplotlib_panel_alignment

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "julia_runner", "output", "data")   # per-mech box_states*.csv
FIGS = os.path.join(HERE, "..", "julia_runner", "output", "figs")   # root: png/ + artifacts/
PNGS = os.path.join(FIGS, "png")        # raster figures (deliverable images)
ARTS = os.path.join(FIGS, "artifacts")  # svg/pdf + alignment QA + bias CSVs
os.makedirs(PNGS, exist_ok=True)
os.makedirs(ARTS, exist_ok=True)

# (family label, Okabe-Ito colour, members) — 30 mechanisms in six lumping
# families; the family colour is the primary encoding, member curves shade the
# family band.
FAMILIES = [
    ("CBM", "#0072B2",
     ["nmhc9", "cbm4", "cbmz_bb", "cbmz_mosaic", "cb05_sorg_aq", "cb05_sorg_vbs_aq"]),
    ("RADM2/RACM", "#E69F00",
     ["radm2", "radm2sorg", "racm", "racm_mim", "racmpm", "racmsorg", "gocartracm"]),
    ("RACM sorg/SOA", "#009E73",
     ["racmsorg_aqchem", "racm_esrlsorg", "racm_esrlsorg_aqchem",
      "racm_soa_vbs", "racm_soa_vbs_aqchem", "racm_soa_vbs_het"]),
    ("CRI", "#CC79A7",
     ["crimech", "cri_mosaic_4bin_aq", "cri_mosaic_8bin_aq"]),
    ("MOZART", "#000000",
     ["mozart", "mozcart", "t1_mozcart", "mozart_mosaic_4bin", "mozart_mosaic_4bin_aq"]),
    ("SAPRC", "#D55E00",
     ["saprc99", "saprc99_mosaic_4bin_vbs2", "saprc99_mosaic_8bin_vbs2_aq"]),
]
NA = 6.02214076e17          # mol/m3 -> molec/cm3
# The 31st trace: MCM v3.3.1 isoprene hosted on the same TUV-x photolysis
# table as the WRF drivers — a dashed black reference curve drawn above every
# family band. Resolves through the crosswalk like any member
# (mech=mcm_isoprene_tuvx; ISOP_PARENT -> C5H8).
MCM_MECH = "mcm_isoprene_tuvx"
MCM_LABEL = "MCM v3.3.1 isoprene (TUV-x hosted)"
# The 32nd trace: GEOS-Chem v14.5 fullchem gas-only, hosted on its own
# 168-channel TUV-x table (same driver, same urban scenario, same 40N/0E
# solar geometry) — a dash-dot black reference curve. GEOS-Chem naming
# resolves through the crosswalk (HCHO -> CH2O, HONO -> HNO2, CH3OH -> MOH).
GC_MECH = "geoschem_fullchem_tuvx"
GC_LABEL = "GEOS-Chem v14.5 fullchem (TUV-x hosted)"
# The 33rd trace: the SAME GEOS-Chem run + the 62 gc-het-uptake rows
# (prescribed time-interpolated scenario, commits a5350d3..a693084) —
# dotted black.  Same freeze and species set as the gas-only reference,
# so its names resolve through the gas-only crosswalk rows (aliased
# below); the box states come from the het run's own CSV.
GC_HET_MECH = "geoschem_fullchem_het"
GC_HET_FNAME = "box_states_diurnal_het.csv"
GC_HET_LABEL = "GEOS-Chem v14.5 + het uptake (62 rows)"
# (mechanism, box-states file, linestyle, legend label) — reference
# overlays drawn above every family band: MCM dashed, GEOS-Chem gas-only
# dash-dot, GEOS-Chem + het dotted (the achromatic-linestyle grammar;
# the solid black family proxies are MOZART).
REFS = [(MCM_MECH, "box_states_diurnal.csv", "--", MCM_LABEL),
        (GC_MECH, "box_states_diurnal.csv", "-.", GC_LABEL),
        (GC_HET_MECH, GC_HET_FNAME, ":", GC_HET_LABEL)]
XWALK_ALIAS = {GC_HET_MECH: GC_MECH}   # crosswalk rows live under the
                                       # gas-only mechanism name
AXIS_FLOOR = 1e-2           # molec/cm3: below this the signal is solver noise;
                            # clipping (not masking) keeps every curve CONNECTED
                            # along the floor — night NO renders as a flat
                            # below-detection line instead of broken segments
SMOOTH_K = 3                # centred moving-average window (samples) in log10
                            # space; with the 600 s saveat this spans 30 min —
                            # far below any diurnal feature, it only removes
                            # residual sampling corners on the rendered line
PANELS = ["O3", "NO", "NO2", "OH", "HO2", "HCHO", "H2O2", "PAN", "ISOP"]

# Panels resolve per mechanism through julia_runner/data/species_crosswalk.csv — the single
# source of truth for species aliases (RACM hydroxyl HO, mozart CH2O / cb05
# form for formaldehyde, the isoprene PARENT column: RACM ISO, CRI C5H8,
# SAPRC ISOPRENE; RACM's ISOP is the peroxy adduct, never the parent).
PANEL_CONCEPT = {"ISOP": "ISOP_PARENT"}   # every other panel == its concept


def _load_crosswalk():
    with open(os.path.join(HERE, "..", "julia_runner", "data", "species_crosswalk.csv")) as f:
        return {(mech, concept): species.lower()
                for concept, mech, species in csv.reader(f)
                if concept != "concept"}


XWALK = _load_crosswalk()

_CACHE = {}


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


def states_for(mech, fname="box_states_diurnal.csv"):
    """Cached (t_hours, lowercase-name -> values [molec/cm3]) read, or None
    while a run is missing.  fname is parameterized so sibling figures can
    read variant runs of the same mechanism (e.g. the het box states)."""
    if (mech, fname) not in _CACHE:
        path = os.path.join(DATA, mech, fname)
        if not os.path.exists(path):
            _CACHE[(mech, fname)] = None
        else:
            with open(path) as f:
                rows = list(csv.reader(f))
            t = [float(r[0]) / 3600.0 for r in rows[1:]]
            data = {n.strip().lower(): [float(row[i]) * NA for row in rows[1:]]
                    for i, n in enumerate(rows[0][1:], start=1) if n.strip()}
            _CACHE[(mech, fname)] = (t, data)
    return _CACHE[(mech, fname)]


def _smooth_log(vals, k=SMOOTH_K):
    """Centred moving average in log10 space — smooth CONNECTED rendering.

    Physics stays intact: real gradients (dawn NO rise, evening NO collapse)
    span many samples now that the driver's photolysis is a continuous
    linear interpolation, so a k=3 (30 min) window only files off sampling
    corners; a genuine fast transient cannot hide inside it.
    """
    if k < 3 or len(vals) < k:
        return vals
    logs = [math.log10(v) for v in vals]
    half = k // 2
    out = []
    for i in range(len(logs)):
        j0, j1 = max(0, i - half), min(len(logs), i + half + 1)
        out.append(10.0 ** (sum(logs[j0:j1]) / (j1 - j0)))
    return out


def species_series(panel, mech, linear=False, fname="box_states_diurnal.csv"):
    """(t, values) of `panel` for one mechanism, or None if it has no such species."""
    got = states_for(mech, fname)
    if got is None:
        return None
    t, data = got
    token = XWALK.get((XWALK_ALIAS.get(mech, mech),
                       PANEL_CONCEPT.get(panel, panel)))
    if token is None or token not in data:
        return None
    if linear:   # clip solver undershoot only; night trace renders as zero
        return t, [v if v > 0.0 else 0.0 for v in data[token]]
    vals = [v if v >= AXIS_FLOOR else AXIS_FLOOR for v in data[token]]
    return t, _smooth_log(vals)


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
        "xtick.labelsize": 7.5,    # 7 would push mathtext superscripts to 4.9 pt,
        "ytick.labelsize": 7.5,    # below the 5 pt journal glyph floor
    })

    bands = night_bands()

    fig, axes = plt.subplots(3, 3, figsize=(7.2, 6.2), sharex=True)
    for ax, panel in zip(axes.flat, PANELS):
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        lo, hi = math.inf, -math.inf
        for fam_label, color, members in FAMILIES:
            for mech in members:
                series = species_series(panel, mech, linear=args.linear)
                if series is None:
                    continue
                t, vals = series
                # 30 thin translucent curves: family agreement reads as a
                # saturated band, disagreements as spread
                ax.plot(t, vals, color=color, lw=0.7, alpha=0.55)
                finite = [v for v in vals if math.isfinite(v)]
                if finite:
                    lo = min(lo, min(finite))
                    hi = max(hi, max(finite))
        if args.linear:
            if hi < lo:                    # species absent everywhere: keep the panel
                lo, hi = 0.0, 1.0          # visibly empty rather than dropping it
            ax.set_ylim(max(0.0, lo - 0.07 * (hi - lo)), hi * 1.07)
            # ScalarFormatter's magnitude offset (1e12) defaults to the axis
            # top-LEFT — exactly under the panel letters. Move it top-right
            # (its x is in axes fraction and survives the per-draw y
            # refresh) and render it as mathtext.
            ax.yaxis.get_major_formatter().set_useMathText(True)
            ot = ax.yaxis.get_offset_text()
            ot.set_position((1.0, 1.0))
            ot.set_ha("right")
        else:
            if hi <= lo:                   # species absent everywhere: keep the panel
                lo, hi = 1e-2, 1e0         # visibly empty rather than dropping it
            ax.set_yscale("log")
            ax.set_ylim(lo * 0.4, hi * 4.0)
            if hi / lo < 30.0:             # a sub-decade span packs the minor ticks
                ax.minorticks_off()        # against the edges — drop them
        # Reference curves, drawn AFTER the family loop so they ride on top
        # of every band (REFS: MCM dashed, GEOS-Chem gas-only dash-dot,
        # GEOS-Chem + het dotted — all black, the achromatic-linestyle
        # grammar for hosted references; the solid black family proxies are
        # MOZART). The axes belong to the 30 WRF conversions alone — the
        # references adapt to them: np.clip to the ylim keeps every drawn
        # vertex inside the axes (out-of-range vertices fail the collision
        # auditor even where the renderer would hide them).
        for ref_mech, ref_fname, ls, _label in REFS:
            ref = species_series(panel, ref_mech, linear=args.linear,
                                 fname=ref_fname)
            if ref is None:
                print(f"[warn] {panel}: reference trace missing "
                      f"(no {ref_mech} run or crosswalk row)")
                continue
            t, vals = ref
            y0, y1 = ax.get_ylim()
            ax.plot(t, np.clip(vals, y0, y1), color="black", ls=ls, lw=1.2, zorder=5)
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

    # one legend entry per family (colour proxy line, member count in the
    # label) ...plus the three reference overlays built from REFS: dashed
    # (MCM), dash-dot (GEOS-Chem gas-only), dotted (GEOS-Chem + het) — all
    # lw=1.2 black; the solid black family proxies (MOZART) keep their
    # glyph, so all four line grammars stay distinct in the legend while
    # the references ride above the members. Nine entries fit as 3 x 3.
    proxies = [plt.Line2D([], [], color=color, lw=1.2)
               for _, color, _ in FAMILIES]
    labels = [f"{fam} ({len(m)})" for fam, _, m in FAMILIES]
    proxies += [plt.Line2D([], [], color="black", ls=ls, lw=1.2)
                for _, _, ls, _ in REFS]
    labels += [label for _, _, _, label in REFS]
    fig.legend(proxies, labels, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.012),
               fontsize=6.5, handlelength=1.3, columnspacing=1.0, labelspacing=0.35)

    fig.subplots_adjust(left=0.075, right=0.99, top=0.955, bottom=0.135,
                        wspace=0.26, hspace=0.42)
    stem = os.path.join(ARTS, "figure_wrf_box_diurnal_species"
                        + ("_linear" if args.linear else ""))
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
