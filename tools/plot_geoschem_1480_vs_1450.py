#!/usr/bin/env python
"""Figure: GEOS-Chem fullchem 14.8.0 vs 14.5.0 — the SAME 4-day TUV-x
diurnal het box on both freezes, plus the SO2-multiphase-activated variant
of the 14.8.0 run (the 14.8.0-vs-14.5.0 comparison, 2026-11-01).

Structural gap (from the frozen YAMLs): 14.8.0 = 363 species / 1089
reactions vs 14.5.0's 357 / 1080.  New species: MDL (methanediol) + the
six multiphase ledger tracers (PSO4MP/PHMSMP/LHMSMP aerosol-side,
PHMSAQ/LHMSAQ/... cloud-side tags).  6 equations rewritten (product
tagging PH2SO4/PHMSAQ, the cloud/aerosol channel split PSO4AQ vs PSO4MP),
15 added — the 5 SO2uptkBy* uptake rows (SUL+ORC surfaces, rh>=50 gate),
the 2 flat gc-het-so2-mp laws (HMSDecomp/HMSOxidation over
KaqHMS/KaqHMS2), K_MDL (CH2O => MDL cloud uptake, live in the default
scenario through CldFr/LWC), and the MDL + OH gas row (the +1 gas
reaction, 966 vs 965).

Three traces per panel, identical scenario/ICs everywhere:
  14.5.0        115 het rows, prescribed scenario (the P1-P3 baseline)
  14.8.0        123 rows, same scenario; the P4 SO2-multiphase scenario
                fields sit at their 0 defaults — only K_MDL (CldFr/LWC
                are scenario inputs it already reads) and the MDL + OH
                gas row are live, so this trace ≈ 14.5.0 except CH2O/MDL
  14.8.0 SO2MP  + gamma_SO2_{TMI,H2O2,O3,NO2,CH2O} = 1e-4/5e-5/5e-5/
                1e-6/1e-5 (representative mid-range; the Fortran derives
                each from aerosol state through reactive-diffusion
                resistor models — Gap 3) + KaqHMS = 3.6e-7 1/s and
                KaqHMS2 = 1.08e-21 cm3/molec/s (exact SetHetState
                closed forms at the scenario state: pH 4, 298 K)

Figure contract:
1. Core conclusion: with the P4 fields at defaults the 14.8.0 box
   reproduces 14.5.0 near-exactly outside CH2O (the K_MDL cloud sink) and
   the new tracers — the upgrade is structurally non-perturbing; the
   SO2MP-activated run then shows what the new multiphase chemistry DOES:
   an extra SO2 loss channel whose products land in the aerosol-tagged
   ledger (PSO4MP/PHMSMP), the cloud tags (PSO4AQ/PHMSAQ) unchanged
   (cloud chemistry untouched by the P4 fields).
2. Evidence chain: each panel = one species, three traces from the
   identical 4-day TUV-x diurnal box (night bands mark the shared
   photolysis off-state); species absent from 14.5.0's state vector
   (MDL + the MP tracers) plot as the 14.5.0 floor — the legend says so.
3. Archetype: quantitative grid (3 x 4), log y, night shading.
4. Backend: Python / matplotlib; QA vendored in tools/figure_qa/.
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment QA;
   every log-axis figure ships a --linear twin (repo convention).

Machinery is REUSED from the committed figure scripts: the solar-sidecar
reader + night bands from tools/plot_photolysis_diurnal.py, the
box-state CSV loader (mol/m3 -> molec/cm3 inside) from
tools/plot_wrf_box_diurnal_species.py.  The companion CSV (all species,
end-state values + 14.8.0/14.5.0 ratios, biggest movers first) is this
figure's complete gap table.

Input:  julia_runner/output/data/geoschem_fullchem_het/box_states_diurnal_het.csv (14.5.0)
        julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_het.csv (14.8.0)
        julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_so2mp.csv (14.8.0 activated)
        julia_runner/data/photolysis_solar_diurnal_geoschem.csv (night bands)
Output: julia_runner/output/figs/png/figure_geoschem_1480_vs_1450.png (svg/pdf + QA artifacts in figs/artifacts/)
        julia_runner/output/figs/artifacts/figure_geoschem_1480_vs_1450_delta.csv
"""

import argparse
import math
import os
import sys

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "figure_qa"))
from audit_panel_alignment import require_matplotlib_panel_alignment

# Reuse (repo directive: build on the existing plotting scripts)
from plot_photolysis_diurnal import load_solar, night_bands
from plot_wrf_box_diurnal_species import states_for

DATA = os.path.join(HERE, "..", "julia_runner", "output", "data")   # per-mech box_states*.csv
FIGS = os.path.join(HERE, "..", "julia_runner", "output", "figs")   # root: png/ + artifacts/
PNGS = os.path.join(FIGS, "png")        # raster figures (deliverable images)
ARTS = os.path.join(FIGS, "artifacts")  # svg/pdf + alignment QA + bias CSVs
os.makedirs(PNGS, exist_ok=True)
os.makedirs(ARTS, exist_ok=True)
MECH_1450 = "geoschem_fullchem_het"
MECH_1480 = "geoschem_fullchem_het_1480"
RUNS = [  # (label, mech, csv) — trace order fixes the palette order
    ("14.5.0 (115 het rows, prescribed scenario)",
     MECH_1450, "box_states_diurnal_het.csv"),
    ("14.8.0 (123 rows; SO2-multiphase fields at 0 defaults)",
     MECH_1480, "box_states_diurnal_het.csv"),
    ("14.8.0 SO2MP-activated ($\\gamma_{SO2}$ + KaqHMS on)",
     MECH_1480, "box_states_diurnal_so2mp.csv"),
]
SOLAR = os.path.join(HERE, "..", "julia_runner", "data", "photolysis_solar_diurnal_geoschem.csv")
DAYS = 4.0                     # must match the box driver horizon
DELTA_CSV = os.path.join(ARTS, "figure_geoschem_1480_vs_1450_delta.csv")

# 12 species in story order: substrates (row 1), sulfur products + MDL
# (row 2), the 14.8.0-only multiphase/cloud ledger tracers (row 3).
PANELS = ["SO2", "CH2O", "H2O2", "O3",
          "SO4", "HMS", "MDL", "PSO4AQ",
          "PSO4MP", "PHMSMP", "PHMSAQ", "LHMSMP"]

# fixed-order Okabe-Ito triple (validated: worst adjacent CVD dE 11.0,
# normal 25.8, all lightness/chroma/contrast checks pass) — blue stays
# the 14.5.0 reference hue it is in figure_geoschem_het_vs_gas, vermillion
# the het-side hue; the dashed middle trace is the secondary encoding
# where the blue/vermillion traces coincide (they nearly do — that is the
# structural-equivalence finding).
COLORS = ["#0072B2", "#D55E00", "#009E73"]
LSTYLE = ["solid", "dashed", "solid"]

TOP_TICK_FRAC = 0.88           # a decade label above this panel height
                               # merges into the title strip (see below)


def series(t_len, states, key):
    """Trace for one run; species absent from that run's state vector
    (the 14.5.0 mechanism has no MDL/MP tracers) plot as its floor."""
    if states is not None and key in states:
        return np.asarray(states[key])
    return np.zeros(t_len)


def draw_grid(axes, panels, t, runs, bands, linear):
    """One three-trace comparison grid."""
    for letter, (ax, name) in enumerate(zip(axes.flat, panels)):
        key = name.lower()
        traces = [series(len(t), st, key) for _, _, st in runs]
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        pos = np.concatenate([tr[tr > 0.0] for tr in traces])
        if pos.size == 0:                    # absent everywhere (only a
            lo, hi = 1e-2, 1e0               # missing-input guard; the
        else:                                # panel list guarantees signal)
            lo, hi = float(pos.min()), float(pos.max())
        if linear:
            ax.set_ylim(0.0, hi * 1.07)
            for tr, c, ls in zip(traces, COLORS, LSTYLE):
                ax.plot(t, np.clip(np.maximum(tr, 0.0), 0.0, hi * 1.07),
                        color=c, lw=1.2, ls=ls)
            ax.yaxis.get_major_formatter().set_useMathText(True)
            ot = ax.yaxis.get_offset_text()
            ot.set_position((1.0, 1.0))
            ot.set_ha("right")
        else:
            if hi <= lo:
                lo, hi = 1e-2, 1e0
            ax.set_yscale("log")
            ax.set_ylim(lo * 0.4, hi * 4.0)
            if hi / lo < 30.0:
                ax.minorticks_off()
            # top-decade clearance + floor clipping — same collision-QA
            # contract as the het_vs_gas grid (see its comments)
            y0, y1 = ax.get_ylim()
            l0, l1 = math.log10(y0), math.log10(y1)
            ticks = [10.0 ** k for k in range(math.floor(l0), math.ceil(l1))
                     if (k - l0) / (l1 - l0) <= TOP_TICK_FRAC]
            if ticks:
                ax.set_yticks(ticks)
            for tr, c, ls in zip(traces, COLORS, LSTYLE):
                ax.plot(t, np.clip(tr, y0, y1), color=c, lw=1.2, ls=ls)
        ax.set_xlim(0, DAYS * 24.0)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(name, loc="left", x=0.075, fontsize=8, pad=8)
        ax.text(-0.02, 1.03, chr(ord("a") + letter), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")


def finish_figure(fig, axes, stem, labels, bottom, hspace):
    """Shared finishing: axis labels, foot legend, provenance, QA, export."""
    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")

    fig.legend([plt.Line2D([], [], color=c, lw=1.2, ls=ls)
                for c, ls in zip(COLORS, LSTYLE)],
               labels,
               ncol=1, loc="lower center", bbox_to_anchor=(0.5, -0.005),
               fontsize=6.5, handlelength=1.9, columnspacing=1.5,
               labelspacing=0.35)
    fig.text(0.5, -0.058,
             "identical 4-day TUV-x diurnal box (SO2 seeded 0.4 ppb, "
             "polluted-urban scenario; night shading = zenith > 90 deg); "
             "MDL + the MP/cloud tracers are absent from the 14.5.0 state "
             "vector (floor) — the dashed 14.8.0 default sits on 14.5.0 "
             "outside CH2O/MDL",
             ha="center", va="bottom", fontsize=6, color="0.25")

    fig.subplots_adjust(left=0.085, right=0.99, top=0.94, bottom=bottom,
                        wspace=0.28, hspace=hspace)
    require_matplotlib_panel_alignment(
        fig, json_out=stem + ".alignment.json",
        overlay_svg=stem + ".alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    fig.savefig(f"{stem}.svg", bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(os.path.join(PNGS, os.path.basename(stem) + ".png"),
                dpi=600, bbox_inches="tight")
    print("wrote", stem + ".{pdf,svg,png}")


def write_delta_csv(runs):
    """The complete gap table: every species in either het run, end-state
    (t = 96 h) concentrations + 14.8.0-vs-14.5.0 ratios, biggest movers
    (|log10 ratio|, activated run) first."""
    import csv as _csv
    s1450, s1480 = runs[0][2], runs[1][2]   # explicit: a genexp unpack here
    keys = sorted(set(s1450) | set(s1480))  # shifts every column by one run
    rows = []
    for k in keys:
        e1450 = s1450.get(k, [0.0])[-1]
        e1480 = s1480.get(k, [0.0])[-1]
        esmp = runs[2][2].get(k, [0.0])[-1]
        r_def = e1480 / e1450 if e1450 > 0.0 else (math.inf if e1480 > 0.0 else 0.0)
        r_smp = esmp / e1450 if e1450 > 0.0 else (math.inf if esmp > 0.0 else 0.0)
        rank = abs(math.log10(r_smp)) if 0.0 < r_smp < math.inf else \
            (8.0 if (r_smp == math.inf) else 0.0)
        rows.append((rank, k, e1450, e1480, esmp, r_def, r_smp))
    rows.sort(key=lambda r: -r[0])
    def _fmt(x):
        return f"{x:.6e}" if math.isfinite(x) else "inf"

    with open(DELTA_CSV, "w", newline="") as f:
        w = _csv.writer(f)
        w.writerow(["species", "end_1450", "end_1480", "end_1480_so2mp",
                    "ratio_1480_1450", "ratio_so2mp_1450"])
        for _, k, e0, e1, e2, r1, r2 in rows:
            w.writerow([k, f"{e0:.6e}", f"{e1:.6e}", f"{e2:.6e}",
                        _fmt(r1), _fmt(r2)])
    print("wrote", DELTA_CSV, f"({len(rows)} rows)")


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

    loaded = []
    for label, mech, fname in RUNS:
        got = states_for(mech, fname)
        assert got is not None, f"missing {mech}/{fname} — run the het box first"
        loaded.append((label, fname, got[1]))
    t_ref = states_for(RUNS[0][1], RUNS[0][2])[0]
    for label, mech, fname in RUNS[1:]:
        t2 = states_for(mech, fname)[0]
        assert np.array_equal(np.asarray(t_ref), np.asarray(t2)), \
            "the three runs must share a time grid"
    ts, zen, _ = load_solar(SOLAR)
    bands = night_bands(ts, zen, days=DAYS)

    suffix = "_linear" if args.linear else ""
    fig, axes = plt.subplots(3, 4, figsize=(7.2, 5.1), sharex=True)
    draw_grid(axes, PANELS, t_ref, loaded, bands, args.linear)
    finish_figure(fig, axes, os.path.join(ARTS, "figure_geoschem_1480_vs_1450"
                                          + suffix),
                  [lbl for lbl, _, _ in RUNS], bottom=0.175, hspace=0.42)
    plt.close(fig)

    if not args.linear:          # variant-independent table: log mode writes it
        write_delta_csv(loaded)


if __name__ == "__main__":
    main()
