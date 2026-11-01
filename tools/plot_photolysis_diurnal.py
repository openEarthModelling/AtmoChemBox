#!/usr/bin/env python3
"""Figure: the photolysis forcing behind the diurnal box runs (3 x 5 panels).

Figure contract:
1. Core conclusion: the diurnal photolysis shared by all thirty WRF box runs
   is driven by exactly two pvlib solar-geometry inputs (apparent zenith,
   Earth-Sun distance) evaluated hourly in TUV-x, and the box actually
   integrates a 60 s linear interpolation of that hourly table (the smooth-J
   forcing of commit 0afe1c1) — both documented here in one view.
2. Evidence chain: row 1 = the drivers (zenith with the 90 deg day/night
   threshold, Earth-Sun distance near aphelion) + the envelope of all 42
   channels; rows 2-5 = twelve key channels, each drawn as the driver sees
   it — open circles = hourly TUV-x table nodes, line = 60 s interpolation.
3. Archetype: quantitative grid (3 x 5), log y on J panels, night shading.
4. Backend: Python / matplotlib; QA vendored in-repo (tools/figure_qa/).
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment QA.

No pvlib: the drivers are read from the persisted sidecar
julia_runner/data/photolysis_solar_diurnal.csv (written by scripts/tuv_photolysis.py at
generation time), so the figure shows exactly the values that drove TUV-x —
never a recomputation. Night bands interpolate the sidecar zenith onto a
5-min grid and cut at 90 deg, matching the driver scenario
(40 N / 0 E, 2026-07-01 + 4 d, hourly nodes).

Facts encoded rather than hidden: 9 of the 42 channel names are duplicate
WRF spellings of the same TUV-x reaction (identical columns, overlaid); the
effectively-off channels Pj_n2o (~3e-25 s-1) and Pj_fmcl (pinned to zero,
no TUV-x channel) ride the log floor in the envelope panel.

Input:  julia_runner/data/photolysis_j_diurnal.csv, julia_runner/data/photolysis_solar_diurnal.csv
Output: julia_runner/output/figs/png/figure_photolysis_diurnal.png (svg/pdf + QA artifacts in figs/artifacts/)

Companion: `--linear` re-renders the J panels with LINEAR y axes
(figure_photolysis_diurnal_linear.*) — log shows the dynamic range, linear
the absolute magnitudes (night sits honestly on zero). The driver panels are
linear quantities by nature and never switch.
"""

import argparse
import csv
import os
import sys

import numpy as np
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
JTABLE = os.path.join(HERE, "..", "julia_runner", "data", "photolysis_j_diurnal.csv")
STABLE = os.path.join(HERE, "..", "julia_runner", "data", "photolysis_solar_diurnal.csv")

DAYS = 4.0                     # must match the table generation scenario
FINE_STEP = 60.0               # s — the driver's photolysis callback grid
BAND_STEP = 300.0              # s — night-band resolution from the sidecar
FLOOR = 1e-9                   # s-1: below this the channel is off/floor-
                              # clipped (Pj_n2o, Pj_fmcl) — clipping keeps
                              # every curve connected along the floor
KEY = ["Pj_no2", "Pj_o31d", "Pj_o33p",          # photostationary trio
       "Pj_hno2", "Pj_hno3", "Pj_n2o5",         # reactive-nitrogen reservoirs
       "Pj_h2o2",                               # HOx source
       "Pj_ch2or", "Pj_ch2om",                  # formaldehyde, both channels
       "Pj_no3o", "Pj_no3o2",                   # daytime NO3 loss (no3o = max)
       "Pj_pan"]


def load_j():
    """(t_s ndarray, {channel: hourly J ndarray}) from the diurnal table."""
    with open(JTABLE) as f:
        rows = list(csv.reader(f))
    channels = rows[0][1:]
    data = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    t = np.array([float(r[0]) for r in rows[1:]])
    return t, {ch: data[:, i] for i, ch in enumerate(channels)}


def load_solar(path=STABLE):
    """(t_s, zenith_deg, esd_au) ndarrays from the persisted sidecar.

    path is parameterized so sibling figures can read another scenario's
    sidecar (e.g. the _geoschem one) without duplicating the reader."""
    with open(path) as f:
        rows = list(csv.reader(f))
    data = np.array([[float(x) for x in r] for r in rows[1:]])
    return data[:, 0], data[:, 1], data[:, 2]


def night_bands(t, zen, days=DAYS):
    """[(h0, h1)] night intervals: sidecar zenith interpolated onto a
    BAND_STEP grid, cut at 90 deg (same threshold as the driver)."""
    fine = np.arange(0.0, days * 86400.0 + BAND_STEP, BAND_STEP)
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
        bands.append((h0, days * 24.0))
    return bands


def draw_j_panel(ax, t, vals, linear, nodes=True):
    """One channel: 60 s interpolated forcing (line) + hourly nodes (circles).

    The line is exactly what wrf_box.jl feeds the solver between table nodes
    (np.interp == the driver's linear interpolation, edge-held at the ends);
    night renders as the connected floor line in log mode, honest zero in
    linear mode.
    """
    fine = np.arange(0.0, DAYS * 86400.0 + FINE_STEP, FINE_STEP)
    interp = np.interp(fine, t, vals)
    cl = np.maximum(interp, FLOOR)
    tf = fine / 3600.0
    if linear:
        finite = interp[interp > 0.0]
        lo = finite.min() if len(finite) else 0.0
        hi = interp.max()
        if hi <= lo:
            lo, hi = 0.0, 1.0
        ax.set_ylim(max(0.0, lo - 0.07 * (hi - lo)), hi * 1.07)
        # magnitude offset text: default top-LEFT lands under the panel
        # letter — move top-right, mathtext (same fix as the species figure)
        ax.yaxis.get_major_formatter().set_useMathText(True)
        ot = ax.yaxis.get_offset_text()
        ot.set_position((1.0, 1.0))
        ot.set_ha("right")
    else:
        finite = cl[cl > FLOOR]
        lo = FLOOR if not len(finite) else finite.min()
        hi = interp.max()
        if hi <= lo:
            lo, hi = FLOOR, 1.0
        ax.set_yscale("log")
        ax.set_ylim(lo * 0.4, hi * 6.0)   # 6x headroom: a 4x top parks the
        if hi / lo < 30.0:                # topmost decade tick so high its
            ax.minorticks_off()           # label merges with the title strip
    # Clip the DRAWN line to the visible ylim: below-limit vertices (log
    # night floor below lo*0.4, linear zero below the 7% pad) are invisible
    # either way — matplotlib clips at render — but unclipped vertices ride
    # the PDF content stream outside the axes and the collision auditor
    # flags the panel below's title. Same pixels, honest path geometry.
    y0, y1 = ax.get_ylim()
    ax.plot(tf, np.clip(interp if linear else cl, y0, y1),
            color="black", lw=0.8)
    if nodes:
        day = vals > 0.0
        ax.plot(t[day] / 3600.0, vals[day], "o", ms=1.8, mfc="none",
                mec="0.35", mew=0.5)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--linear", action="store_true",
                    help="companion variant with linear y axes on J panels")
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

    t, j = load_j()
    ts, zen, esd = load_solar()
    bands = night_bands(ts, zen)
    th = t / 3600.0

    fig, axes = plt.subplots(5, 3, figsize=(7.2, 7.4), sharex=True)
    letter = 0

    def setup(ax, title, ylabel=None):
        nonlocal letter
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        ax.set_xlim(0, DAYS * 24.0)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(title, loc="left", x=0.075, fontsize=8, pad=8)
        ax.text(-0.02, 1.03, chr(ord("a") + letter), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")
        if ylabel:
            ax.set_ylabel(ylabel)
        letter += 1

    # a — apparent zenith: the primary driver, with the day/night threshold
    ax = axes[0, 0]
    setup(ax, "apparent zenith", "zenith (deg)")
    ax.plot(th, zen, color="black", lw=1.2)
    ax.axhline(90.0, ls="--", lw=0.6, color="0.45")
    # Label INSIDE a midnight night-band (the curve is up at ~110 deg there,
    # the band has no stroked edge, and every dawn/dusk crossing is cleared);
    # the right edge, where it used to sit, is crossed by the final dusk.
    ax.text(0.255, 90.0 / 180.0 - 0.045, "90$^\\circ$", transform=ax.transAxes,
            ha="center", va="top", fontsize=6, color="0.30")
    ax.set_ylim(0, 180)

    # b — Earth-Sun distance: the other TUV-x input, near-constant in July
    ax = axes[0, 1]
    setup(ax, "Earth-Sun distance", "distance (AU)")
    ax.plot(th, esd, color="black", lw=1.2)
    span = float(esd.max() - esd.min())
    pad = max(span * 0.25, 1e-8)
    ax.set_ylim(float(esd.min()) - pad, float(esd.max()) + pad)
    # near-1.016 values -> ScalarFormatter offset text: relocate top-right
    # (same fix as the J panels) or it lands under the panel letter. The
    # 4-day variation itself is quoted in the figure-foot note: any in-panel
    # placement straddles night-band edges (the curve fills the tight ylim)
    # and the title strip is taken by the title and the offset text.
    ax.yaxis.get_major_formatter().set_useMathText(True)
    ot = ax.yaxis.get_offset_text()
    ot.set_position((1.0, 1.0))
    ot.set_ha("right")

    # c — envelope of all 42 channels (hourly nodes; gray mass + no2 anchor)
    ax = axes[0, 2]
    setup(ax, "all 42 channels", "J (s$^{-1}$)")
    jmax = max(v.max() for v in j.values())
    for ch, vals in j.items():
        if ch == "Pj_no2":
            continue
        if args.linear:
            ax.plot(th, vals, color="0.55", lw=0.6, alpha=0.8)
        else:
            ax.plot(th, np.maximum(vals, FLOOR), color="0.55", lw=0.6, alpha=0.8)
    ax.plot(th, np.maximum(j["Pj_no2"], FLOOR), color="black", lw=1.2)
    # (anchor floor-clipped like the grays: raw night zeros are log -inf and
    # matplotlib writes a below-page sentinel vertex that the collision
    # auditor reads as a column-spanning path)
    if args.linear:
        ax.set_ylim(0.0, jmax * 1.07)
        ax.yaxis.get_major_formatter().set_useMathText(True)
        ot = ax.yaxis.get_offset_text()
        ot.set_position((1.0, 1.0))
        ot.set_ha("right")
    else:
        ax.set_yscale("log")
        ax.set_ylim(FLOOR * 0.4, jmax * 4.0)
    # legend lives at the figure foot (species-figure pattern): in-panel the
    # envelope curves cross both entries at every daylight arc

    # d-o — twelve key channels: the driver's actual forcing + table nodes
    for ax, ch in zip(axes.flat[3:], KEY):
        setup(ax, ch)
        draw_j_panel(ax, t, j[ch], linear=args.linear)

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[1:, 0]:
        ax.set_ylabel("J (s$^{-1}$)")

    # figure-foot legend (panel c key): gray mass = all channels, black =
    # anchor — anchored BELOW the canvas like the species figure (inside, it
    # shares the band with the middle column's "Time (h)" xlabel)
    fig.legend([plt.Line2D([], [], color="0.55", lw=0.6),
                plt.Line2D([], [], color="black", lw=1.2)],
               ["42 channels (hourly TUV-x table)", "Pj_no2 (anchor channel)"],
               ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.005),
               fontsize=6.5, handlelength=1.3, columnspacing=1.5,
               labelspacing=0.35)
    # panel-b story the tight-ylim panel can't carry in-figure (plain text:
    # a mathtext exponent groups as its own trace and self-collides)
    fig.text(0.5, -0.026,
             f"Earth-Sun distance {float(esd.mean()):.4f} AU (near aphelion), "
             f"varying {span / float(esd.mean()) * 100.0:.3f}% over the 4 days",
             ha="center", va="bottom", fontsize=6, color="0.25")

    fig.subplots_adjust(left=0.075, right=0.99, top=0.965, bottom=0.085,
                        wspace=0.30, hspace=0.42)
    stem = os.path.join(ARTS, "figure_photolysis_diurnal"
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
