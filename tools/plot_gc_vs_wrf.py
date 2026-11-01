#!/usr/bin/env python
"""Figure: mechanism/GEOS-Chem concentration ratios over the four-day diurnal
box runs — one panel per concept, the 30 WRF-Chem mechanisms against the
GEOS-Chem v14.5 fullchem reference (TUV-x hosted), plus the daylight bias
table.

Figure contract:
1. Core conclusion: under identical day/night photolysis, driver and
   emissions scenario, the thirty converted WRF-Chem mechanisms track the
   operational-scale GEOS-Chem v14.5 fullchem chemistry to within their
   lumping differences — oxidants and radicals cluster near ratio 1 in
   daylight, while lumped reservoir species (methanol, formic acid, the
   isoprene parent) spread by family, exactly where mechanism design
   philosophies diverge.
2. Evidence chain: each panel = one concept resolved per mechanism through
   julia_runner/data/species_crosswalk.csv; the 30 curves are the six lumping families
   (one Okabe-Ito colour each, same convention as the species figure), the
   black dashed line at ratio 1 IS the GEOS-Chem reference, and the
   companion CSV (figure_gc_vs_wrf_bias.csv) quotes each panel's daylight
   mean bias.
3. Archetype: quantitative grid (3 x 5), log y, night shading.
4. Backend: Python / matplotlib. QA is vendored in-repo (tools/figure_qa/).
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment + collision
   QA.

Only DAYLIGHT save-points are drawn: night concentrations sit below solver
noise, so their ratios are meaningless. Day intervals are the complement of
the night bands from the solar sidecar (5-min grid, zenith > 90 deg cut —
the same builder as the photolysis figure); matplotlib drops the NaN gaps of
the masked series natively, so night renders as honest voids, never bridged.
The mask additionally drops points where GEOS-Chem itself is below 1e-3 x
its 4-day max (reference below its own noise floor -> ratio undefined).

GEOS-Chem species names resolve through the crosswalk like any member:
formaldehyde is CH2O, HONO is HNO2, methanol is MOH (pinned in
scripts/gen_species_crosswalk.py GC_TUVX_ROWS). The GEOS-Chem run hosts its
photolysis on the 168-channel geoschem TUV-x table but shares the driver
scenario, so the night bands come from the same solar sidecar.

Input:  julia_runner/output/data/<mech>/box_states_diurnal.csv (mol/m3, s) over 96 h —
        30 WRF mechanisms + geoschem_fullchem_tuvx as the reference
        denominator; julia_runner/data/photolysis_solar_diurnal.csv for the night bands.
Output: julia_runner/output/figs/png/figure_gc_vs_wrf{,_linear}.png (svg/pdf + QA artifacts in figs/artifacts/)
        + julia_runner/output/figs/artifacts/figure_gc_vs_wrf_bias.csv (30 x 15 rows: mechanism,
        concept, day_mean_ratio, bias_pct — mean of the UN-clipped masked
        ratio over its unmasked daylight save-points).

Companion: `--linear` re-renders the same grid with LINEAR y axes (the log view
shows the dynamic range of the family spread, the linear view the daytime
distance from agreement). Axis ranges come from the 2nd/98th percentiles of
each panel's unmasked ratios — see the comment at the ylim block. The house
rule: every log figure ships its --linear companion.
"""

import argparse
import csv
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
STABLE = os.path.join(HERE, "..", "julia_runner", "data", "photolysis_solar_diurnal.csv")
BIAS_CSV = os.path.join(ARTS, "figure_gc_vs_wrf_bias.csv")

# (family label, Okabe-Ito colour, members) — copied from the species figure
# (not imported: these standalone scripts stay independently runnable) so the
# figures share one family encoding.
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
GC_MECH = "geoschem_fullchem_tuvx"   # the reference denominator (32nd run)
GC_LABEL = "GEOS-Chem v14.5 reference (ratio = 1)"
# Concept panel order (pinned): radicals first, then the oxidant/Nx family,
# then the isoprene parent and the lumped reservoirs where families diverge.
PANELS = ["OH", "HO2", "HCHO", "O3", "NO", "NO2", "PAN", "H2O2", "HNO3",
          "HONO", "ISOP_PARENT", "CH3OH", "CH4", "CO", "HCOOH"]
PANEL_TITLE = {"ISOP_PARENT": "ISOP"}    # every other panel == its concept
GC_FLOOR_FRAC = 1e-3            # mask ratio where GC < 1e-3 x its 4-day max
DAYS = 4.0                      # must match the driver scenario
BAND_STEP = 300.0               # s — night-band resolution from the sidecar
BIAS_HEADER = ["mechanism", "concept", "day_mean_ratio", "bias_pct"]


def _load_crosswalk():
    with open(os.path.join(HERE, "..", "julia_runner", "data", "species_crosswalk.csv")) as f:
        return {(mech, concept): species.lower()
                for concept, mech, species in csv.reader(f)
                if concept != "concept"}


XWALK = _load_crosswalk()

_CACHE = {}


def load_solar():
    """(t_s, zenith_deg, esd_au) ndarrays from the persisted sidecar."""
    with open(STABLE) as f:
        rows = list(csv.reader(f))
    data = np.array([[float(x) for x in r] for r in rows[1:]])
    return data[:, 0], data[:, 1], data[:, 2]


def night_bands(t, zen):
    """[(h0, h1)] night intervals: sidecar zenith interpolated onto a
    BAND_STEP grid, cut at 90 deg (same threshold as the driver)."""
    fine = np.arange(0.0, DAYS * 86400.0 + BAND_STEP, BAND_STEP)
    z = np.interp(fine, t, zen)
    bands, in_night, h0 = [], False, 0.0
    for tf, zv in zip(fine, z):
        night = zv > 90.0
        if night and not in_night:
            h0, in_night = tf / 3600.0, True
        elif not night and in_night:
            bands.append((h0, tf / 3600.0))
            in_night = False
    if in_night:
        bands.append((h0, DAYS * 24.0))
    return bands


def daylight_mask(t_hours, bands):
    """True at save-points outside every night band (half-open: the dawn and
    dusk band edges themselves count as daylight — they are the crossings)."""
    mask = np.ones(len(t_hours), dtype=bool)
    for h0, h1 in bands:
        mask &= ~((t_hours > h0) & (t_hours < h1))
    return mask


def states_for(mech):
    """Cached (t_hours ndarray, lowercase-name -> ndarray) read in mol/m3, or
    None while a run is missing. Ratios are dimensionless, so no unit
    conversion is applied to either numerator or denominator."""
    if mech not in _CACHE:
        path = os.path.join(DATA, mech, "box_states_diurnal.csv")
        if not os.path.exists(path):
            _CACHE[mech] = None
        else:
            with open(path) as f:
                rows = list(csv.reader(f))
            t = np.array([float(r[0]) / 3600.0 for r in rows[1:]])
            data = {n.strip().lower(): np.array([float(row[i]) for row in rows[1:]])
                    for i, n in enumerate(rows[0][1:], start=1) if n.strip()}
            _CACHE[mech] = (t, data)
    return _CACHE[mech]


def series_for(concept, mech):
    """Values ndarray of `concept` for one mechanism, or None if the
    mechanism has no such species (or its run is missing)."""
    got = states_for(mech)
    if got is None:
        return None
    _, data = got
    token = XWALK.get((mech, concept))
    if token is None or token not in data:
        return None
    return data[token]


def masked_ratio(mech_vals, gc_vals, day_mask):
    """mech/GC elementwise, NaN where masked.

    Masked = night (day_mask False) OR the GC reference below its noise
    floor (GC_FLOOR_FRAC x its 4-day max — below that the ratio divides two
    noise numbers). The returned values are UN-clipped: the log rendering
    clips to ylim for drawing, the bias CSV means these raw ratios.
    """
    mech = np.asarray(mech_vals, dtype=float)
    gc = np.asarray(gc_vals, dtype=float)
    ratio = np.full(len(gc), np.nan)
    floor = GC_FLOOR_FRAC * float(np.max(gc)) if len(gc) else 0.0
    if floor <= 0.0:                        # all-zero reference: undefined
        return ratio
    ok = np.asarray(day_mask, dtype=bool) & (gc >= floor)
    ratio[ok] = mech[ok] / gc[ok]
    return ratio


def day_mean(ratio):
    """Mean of the finite (unmasked daylight) entries, or None if all are
    masked — the bias CSV leaves both numeric cells empty for such rows."""
    finite = ratio[np.isfinite(ratio)]
    return float(finite.mean()) if finite.size else None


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
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
    })

    ts, zen, _ = load_solar()
    bands = night_bands(ts, zen)

    t_ref, _ = states_for(GC_MECH)
    day = daylight_mask(t_ref, bands)

    fig, axes = plt.subplots(5, 3, figsize=(7.2, 7.4), sharex=True)
    bias_rows = []

    for ax, concept in zip(axes.flat, PANELS):
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")

        gc = series_for(concept, GC_MECH)
        curves = []                         # (family colour, ratio ndarray)
        for _, color, members in FAMILIES:
            for mech in members:
                vals = series_for(concept, mech)
                if gc is None or vals is None or len(vals) != len(gc):
                    bias_rows.append((mech, concept, None))
                    continue
                r = masked_ratio(vals, gc, day)
                curves.append((color, r))
                bias_rows.append((mech, concept, day_mean(r)))

        finite = np.concatenate([r[np.isfinite(r)] for _, r in curves]) \
            if curves else np.array([])
        # Axis range from the 2nd/98th percentiles, NOT the extremes: at dawn
        # edges GEOS-Chem collapses before the WRF lumps do, so isolated
        # save-points carry ratios of 1e6+ — spanning to them would compress
        # every family band onto the ratio-1 line (the MCM reference tracks
        # the lumps closely enough that its extremes were safe; GC's are
        # not). The drawn curves still clip to the axis, so the spikes pin
        # at the edge instead of stretching it; the bias CSV means are
        # untouched.
        if args.linear:
            if finite.size:
                lo = min(float(np.percentile(finite, 2.0)), 1.0)
                hi = max(float(np.percentile(finite, 98.0)), 1.0)
            else:
                lo, hi = 0.0, 1.0           # concept absent everywhere
            pad = 0.07 * (hi - lo) if hi > lo else 0.07
            ax.set_ylim(max(0.0, lo - pad), hi + pad)
            # ScalarFormatter magnitude offset defaults top-LEFT, under the
            # panel letters — relocate top-right (species-figure fix)
            ax.yaxis.get_major_formatter().set_useMathText(True)
            ot = ax.yaxis.get_offset_text()
            ot.set_position((1.0, 1.0))
            ot.set_ha("right")
        else:
            pos = finite[finite > 0.0]     # zero ratios are log-invalid; the
            if pos.size:                   # clip below parks them on the floor
                lo = min(float(np.percentile(pos, 2.0)) * 0.4, 0.8)
                hi = max(float(np.percentile(finite, 98.0)) * 4.0, 1.25)
            else:
                lo, hi = 1e-2, 1e2
            ax.set_yscale("log")
            ax.set_ylim(lo, hi)
            if hi / lo < 30.0:             # a sub-decade span packs the minor
                ax.minorticks_off()        # ticks against the edges
        # Draw AFTER ylim: np.clip keeps every drawn vertex inside the axes
        # (out-of-range and log-invalid vertices fail the collision auditor
        # even where the renderer would hide them). NaN passes through the
        # clip and renders as the night gaps — never interpolated across.
        y0, y1 = ax.get_ylim()
        for color, r in curves:
            ax.plot(t_ref, np.clip(r, y0, y1), color=color, lw=0.7, alpha=0.55)
        ax.axhline(1.0, color="black", ls="--", lw=1.2, zorder=5)
        ax.set_xlim(0, DAYS * 24.0)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(PANEL_TITLE.get(concept, concept), loc="left", x=0.075,
                     fontsize=8, pad=8)
        # Panel letter ABOVE the axes corner: outside any data line's reach.
        ax.text(-0.02, 1.03, chr(ord("a") + PANELS.index(concept)),
                transform=ax.transAxes, fontsize=8, fontweight="bold",
                va="bottom", ha="left")

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("mechanism / GEOS-Chem ratio")

    # one legend entry per family (colour proxy line, member count in the
    # label) + the dashed ratio=1 line that IS the GEOS-Chem reference
    proxies = [plt.Line2D([], [], color=color, lw=1.2)
               for _, color, _ in FAMILIES]
    labels = [f"{fam} ({len(m)})" for fam, _, m in FAMILIES]
    proxies.append(plt.Line2D([], [], color="black", ls="--", lw=1.2))
    labels.append(GC_LABEL)
    fig.legend(proxies, labels, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.012),
               fontsize=6.5, handlelength=1.3, columnspacing=1.0, labelspacing=0.35)
    fig.text(0.5, -0.033,
             "ratios over daylight only; night values are below solver noise",
             ha="center", va="bottom", fontsize=6, color="0.25")

    fig.subplots_adjust(left=0.075, right=0.99, top=0.965, bottom=0.115,
                        wspace=0.30, hspace=0.42)
    stem = os.path.join(ARTS, "figure_gc_vs_wrf"
                        + ("_linear" if args.linear else ""))
    require_matplotlib_panel_alignment(
        fig, json_out=stem + ".alignment.json",
        overlay_svg=stem + ".alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    fig.savefig(f"{stem}.svg", bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(os.path.join(PNGS, os.path.basename(stem) + ".png"),
                dpi=600, bbox_inches="tight")

    # bias CSV — variant-independent, so both renders write the same table
    with open(BIAS_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(BIAS_HEADER)
        for mech, concept, mean in bias_rows:
            if mean is None:                # concept absent from the mechanism
                w.writerow([mech, concept, "", ""])
            else:
                w.writerow([mech, concept, f"{mean:.6g}",
                            f"{(mean - 1.0) * 100.0:.6g}"])
    print("wrote", stem + ".{pdf,svg,png}")
    print("wrote", BIAS_CSV, f"({len(bias_rows)} rows)")


if __name__ == "__main__":
    main()
