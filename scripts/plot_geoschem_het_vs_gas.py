#!/usr/bin/env python
"""Figure: GEOS-Chem fullchem 4-day diurnal box — the SAME run with and
without the 68 het rows (62 gc-het-uptake + 6 K_MT gc-het-sulfate-seasalt;
Gap 2 driver wiring + direction A step 2
with option B: the rows lower through symbolic_rate with named default-0
scenario parameters, the 16 second-order educts prescribed via
HetScenario.educt_conc): gas-only freeze vs the het freeze driven by the
prescribed time-interpolated scenario (polluted-urban aerosol, SUNCOS from
the TUV-x solar sidecar, RELHUM 30-90 % diurnal crossing CRITRH=35).

Figure contract (re-measured 2026-10-31 after P1 added the 6 K_MT rows):
1. Core conclusion: heterogeneous uptake is a radical-budget story in this
   scenario — HO2 (end 33x) and OH (75x) suppressed, the isoprene-product
   cascade throttled with them (HNO2 0.18, MPAN ~0), N2O5 down ~2000x
   (hydrolysis plus the NO collapse), GLYX carrying the day-night gamma
   row's clean signature (flat nights, daytime decline) — while O3 drops
   ~26 %.  The K_MT rows change the HNO3 panel's story: seasalt uptake
   (gamma=0.5, the family's largest) now depletes HNO3 by ~5 orders
   (end 4e-12 vs 1.2e-7 gas-only), its NIT/NITs products accumulating
   from zero — the coarse-nitrate sink GEOS-Chem expects.
2. Evidence chain: each panel = one species, two traces (gas-only vs het)
   from the identical 4-day TUV-x diurnal box; night bands mark the
   photolysis off-state the two runs share.
3. Archetype: quantitative grid (4 x 3), log y, night shading.
4. Backend: Python / matplotlib (saved preference). QA is vendored in-repo
   (scripts/figure_qa/) — no dependency outside this checkout.
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment + collision +
   glyph-floor QA.

Machinery is REUSED from the committed figure scripts, not re-implemented:
the solar-sidecar reader + night bands are imported from
scripts/plot_photolysis_diurnal.py (its load_solar/night_bands take the
sidecar path / horizon as parameters), the box-state CSV loader and the
mol/m3 -> molec/cm3 conversion from scripts/plot_wrf_box_diurnal_species.py
(its states_for takes the CSV file name as a parameter).  Only the
two-trace comparison layout is specific to this figure.

Input:  julia/output/geoschem_fullchem_tuvx/box_states_diurnal.csv (gas-only)
        julia/output/geoschem_fullchem_het/box_states_diurnal_het.csv (het)
        julia/photolysis_solar_diurnal_geoschem.csv (night bands)
Output: julia/output/figure_geoschem_het_vs_gas.{pdf,svg,png} + QA artifacts.

Companion: `--linear` re-renders with LINEAR y axes
(figure_geoschem_het_vs_gas_linear.*) — log shows the dynamic range (night
radical collapse readable), linear the absolute magnitudes honestly.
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

# Reuse (2026-10-31 directive: build on the existing plotting scripts):
# sidecar + night bands from the photolysis figure, box-state loader (with
# its internal mol/m3 -> molec/cm3 conversion) from the WRF species figure.
from plot_photolysis_diurnal import load_solar, night_bands
from plot_wrf_box_diurnal_species import states_for

OUT = os.path.join(HERE, "..", "julia", "output")
GAS_MECH = "geoschem_fullchem_tuvx"
HET_MECH = "geoschem_fullchem_het"
HET_FNAME = "box_states_diurnal_het.csv"
SOLAR = os.path.join(HERE, "..", "julia", "photolysis_solar_diurnal_geoschem.csv")
DAYS = 4.0                     # must match the box driver horizon

# 12 species in story order: HOx chemistry (row 1), NOy reservoirs (row 2),
# O3 + radical-cascade products + the day-night gamma row (row 3).
PANELS = ["OH", "HO2", "H2O2", "CH2O",
          "NO", "NO2", "N2O5", "HNO3",
          "O3", "HNO2", "MPAN", "GLYX"]

# gas-only vs het: Okabe-Ito blue / vermillion (CVD-safe pair, validated)
GAS_COLOR = "#0072B2"
HET_COLOR = "#D55E00"

TOP_TICK_FRAC = 0.88           # a decade label above this panel height
                               # merges into the title strip (see below)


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

    t, gas = states_for(GAS_MECH)              # t already in hours
    t2, het = states_for(HET_MECH, HET_FNAME)
    assert t2 is not None and het is not None, f"missing {HET_MECH}/{HET_FNAME}"
    assert np.array_equal(np.asarray(t), np.asarray(t2)), \
        "the two runs must share a time grid"
    ts, zen, _ = load_solar(SOLAR)
    bands = night_bands(ts, zen, days=DAYS)

    fig, axes = plt.subplots(3, 4, figsize=(7.2, 5.1), sharex=True)
    for letter, (ax, name) in enumerate(zip(axes.flat, PANELS)):
        key = name.lower()
        assert key in gas and key in het, f"species {name} missing from a run"
        g = np.asarray(gas[key])
        h = np.asarray(het[key])
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        pos = np.concatenate([g[g > 0.0], h[h > 0.0]])
        lo, hi = float(pos.min()), float(pos.max())
        if args.linear:
            ax.set_ylim(0.0, hi * 1.07)
            ax.plot(t, np.clip(np.maximum(g, 0.0), 0.0, hi * 1.07),
                    color=GAS_COLOR, lw=1.2)
            ax.plot(t, np.clip(np.maximum(h, 0.0), 0.0, hi * 1.07),
                    color=HET_COLOR, lw=1.2)
            ax.yaxis.get_major_formatter().set_useMathText(True)
            ot = ax.yaxis.get_offset_text()
            ot.set_position((1.0, 1.0))
            ot.set_ha("right")
        else:
            if hi <= lo:                   # unreachable for these panels,
                lo, hi = 1e-2, 1e0         # but keep the grid total
            ax.set_yscale("log")
            ax.set_ylim(lo * 0.4, hi * 4.0)
            if hi / lo < 30.0:             # a sub-decade span packs the minor
                ax.minorticks_off()        # ticks against the edges — drop them
            # Top-decade clearance: with hi*4 headroom the topmost decade
            # tick can sit ~98% up the panel (N2O5's 10^9 here) — its label
            # then groups with the panel title across the spine and the
            # collision auditor reads every data-path bbox as crossing the
            # group.  Drop decade ticks whose label would sit above
            # TOP_TICK_FRAC; the axis keeps its tight 4x headroom.
            y0, y1 = ax.get_ylim()
            l0, l1 = math.log10(y0), math.log10(y1)
            ticks = [10.0 ** k for k in range(math.floor(l0), math.ceil(l1))
                     if (k - l0) / (l1 - l0) <= TOP_TICK_FRAC]
            if ticks:
                ax.set_yticks(ticks)
            # clip to the ylim: night zeros and t=0 radical initials are
            # log -inf vertices the collision auditor reads as page-spanning
            # paths; the clip renders identical pixels and keeps every trace
            # connected along its floor.
            ax.plot(t, np.clip(g, y0, y1), color=GAS_COLOR, lw=1.2)
            ax.plot(t, np.clip(h, y0, y1), color=HET_COLOR, lw=1.2)
        ax.set_xlim(0, DAYS * 24.0)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(name, loc="left", x=0.075, fontsize=8, pad=8)
        ax.text(-0.02, 1.03, chr(ord("a") + letter), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")

    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")

    # figure-foot legend (in-panel the two traces cross at every dawn arc)
    fig.legend([plt.Line2D([], [], color=GAS_COLOR, lw=1.2),
                plt.Line2D([], [], color=HET_COLOR, lw=1.2)],
               ["gas-only freeze (965 reactions)",
                "het (68 rows: 62 uptake + 6 K_MT, prescribed scenario)"],
               ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.005),
               fontsize=6.5, handlelength=1.3, columnspacing=1.5,
               labelspacing=0.35)
    # run provenance the panels cannot carry (plain text — mathtext exponents
    # group as separate traces and self-collide)
    fig.text(0.5, -0.030,
             "identical 4-day TUV-x diurnal box; het scenario: polluted-urban "
             "aerosol, SUNCOS from the TUV-x solar sidecar, RELHUM 30-90 % "
             "diurnal (night shading = zenith > 90 deg)",
             ha="center", va="bottom", fontsize=6, color="0.25")

    fig.subplots_adjust(left=0.085, right=0.99, top=0.94, bottom=0.135,
                        wspace=0.28, hspace=0.42)
    stem = os.path.join(OUT, "figure_geoschem_het_vs_gas"
                        + ("_linear" if args.linear else ""))
    require_matplotlib_panel_alignment(
        fig, json_out=stem + ".alignment.json",
        overlay_svg=stem + ".alignment.svg",
        tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
    fig.savefig(f"{stem}.svg", bbox_inches="tight")
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(f"{stem}.png", dpi=600, bbox_inches="tight")
    print("wrote", stem + ".{pdf,svg,png}")


if __name__ == "__main__":
    main()
