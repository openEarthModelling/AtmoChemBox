#!/usr/bin/env python3
"""Figures: the KPP reference box vs the frozen ChemMechSim (Julia)
references — the gas pair (Phase-1, unchanged) and the het pair of the SAME
4-day TUV-x diurnal box, plus the complete end-state delta tables.

Two figures per invocation, 3 x 4 panels each:
  gas        the 12 headline gas-phase species (figure_geoschem_het_vs_gas set)
  het_phase2 the aqueous-sulfur 8 + halogen 4 species the het rows move, on
             the Phase-2 het rerun (2026-11-03): the box now drives the REAL
             Fortran het chain per 60 s tick (ConvertAlkToEquiv ->
             SulfurAqChem fills K_MT -> SulfurCldChem/SET_SO2 fills
             K_CLD/K_MDL -> SetStateHet owns State_Het), pins only the 6
             aerosol educts and leaves HCl/HBr/H2O to the evolving state —
             superseding Phase-1's K_CLD/K_MDL timeline playback + pin-9.

Both stacks solve the identical problem instance — same ICs (the Task-3 IC
join), same met (timeline T/NUMDEN/H2O), same photolysis (the 60 s slot-J
table precomputed from the reference run's own TUV-x forcing) — so this is a
direct cross-validation of two independent rate-law stacks: the KPP 3.5.0
Fortran box (gckpp_1480 + origin fullchem_RateLawFuncs + the real host-side
het chain) vs the converted YAML mechanism in ChemMechSim (Julia).

Figure contract:
1. Core conclusion: gas pair — the two stacks agree to ~1e-4 end-state
   relative on every headline species (solver-tolerance scale; part of the
   residual is the ATOL floor, x10 sensitivity 9.6e-5, and the slot-J
   table's %.6e precision floor ~5e-7).  het pair (Phase-2) — O3 agrees
   to ~1% through day 1 (t=24 h ratio 0.995), then the trajectories
   bifurcate: the released HCl/HBr reservoirs drive a stronger halogen
   activation (BrO peak 2.4e9 vs 0.9e9) that crashes KPP O3 to 5.9e8 at
   55.5 h (Julia stays >= 8.5e11); end states O3 0.21x / HMS 2.4e-4x /
   Br2 0.10x / SO2 exhausted on both sides.  The residual gaps are the
   documented chain-vs-Julia deviations (K_CLD three input gaps: H+
   ion-balance vs prescribed, metals 0 vs prescribed, derived vs
   prescribed LWC; K_MDL pure closed form vs in-gate coupling; KaqHMS
   chain-derived vs prescribed 0; fullchem_HetDropChem never called;
   SALA/SALC f_Alk at conc 0) amplified by that divergence — documented
   in kpp_reference_box/README.md Phase-2, no thresholds or gates.
2. Evidence chain: one species per panel, two traces; the companion delta
   CSV (artifacts/) is the complete gap table — every species in either
   state vector, end-state values + KPP/Julia ratios, biggest movers first
   (|log10 ratio| descending), single-side ledger species after.
3. Archetype: quantitative grid (3 x 4), log y, night shading.
4. Backend: Python / matplotlib; QA vendored in tools/figure_qa/.
5. Export: 183 mm width, 7.5 pt base text, pdf+svg+png, alignment QA;
   every log-axis figure ships a --linear twin (repo convention).

Loader hazard (Task-4-carried): the KPP CSV numbers are Fortran ES13.6 —
uppercase E exponents and leading blanks, and when the exponent needs three
digits Fortran DROPS the E to fit the width ('6.125815-106'; only the
C4HVP1/C4HVP2 tails hit such 1e-100-scale floors).  kpp_states_for repairs
that form and parses every value as a float; values are ALREADY molec/cm3
(no NA fold — the box driver writes CGS natively).  The Julia references
store mol/m3 and fold x NA inside states_for (reused, not reinvented);
species names differ only by case within the intersection, so both sides
join lowercase (Task-3 precedent).

Input:  kpp_reference_box/output/{gas_1480,het_1480_phase2}/box_states.csv
        (KPP side; het_1480_phase2 = the Phase-2 real-chain rerun — Phase-1's
        timeline-playback run stays at output/het_1480/ on disk, superseded)
        julia_runner/output/data/geoschem_fullchem_tuvx_1480/box_states_diurnal.csv
        julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_het.csv
        julia_runner/data/photolysis_solar_diurnal_geoschem.csv (night bands)
        kpp_reference_box/gen/census.json (side-set cross-check)
Output: julia_runner/output/figs/png/figure_kpp_vs_chemmechsim_{gas,het_phase2}{,_linear}.png
        (svg/pdf + alignment QA in figs/artifacts/)
        julia_runner/output/figs/artifacts/figure_kpp_vs_chemmechsim_{gas,het_phase2}_delta.csv
"""

import argparse
import csv
import json
import math
import os
import re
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

BOX = os.path.join(HERE, "..", "kpp_reference_box")
FIGS = os.path.join(HERE, "..", "julia_runner", "output", "figs")   # png/ + artifacts/
PNGS = os.path.join(FIGS, "png")        # raster figures (deliverable images)
ARTS = os.path.join(FIGS, "artifacts")  # svg/pdf + alignment QA + delta CSVs
os.makedirs(PNGS, exist_ok=True)
os.makedirs(ARTS, exist_ok=True)
SOLAR = os.path.join(HERE, "..", "julia_runner", "data", "photolysis_solar_diurnal_geoschem.csv")
CENSUS = os.path.join(BOX, "gen", "census.json")
DAYS = 4.0                     # must match the box driver horizon

# (tag, KPP box_states.csv, frozen Julia reference (mech, fname)); the
# panel set per tag is PANELS below.  The het tag carries the _phase2
# suffix so the figure/delta stems land at
# figure_kpp_vs_chemmechsim_het_phase2* (Phase-2 Task-6 fixed artifact
# paths); the KPP side is the Phase-2 rerun at output/het_1480_phase2/.
PAIRS = [
    ("gas",
     os.path.join(BOX, "output", "gas_1480", "box_states.csv"),
     ("geoschem_fullchem_tuvx_1480", "box_states_diurnal.csv")),
    ("het_phase2",
     os.path.join(BOX, "output", "het_1480_phase2", "box_states.csv"),
     ("geoschem_fullchem_het_1480", "box_states_diurnal_het.csv")),
]

# gas pair = the figure_geoschem_het_vs_gas 12; het pair = the aqueous 8
# (row 1-2) + halogen 4 (row 3).  Every panel species must exist on BOTH
# sides (checked loudly below) — nothing is silently skipped.
GAS_PANELS = ["OH", "HO2", "H2O2", "CH2O", "NO", "NO2", "N2O5", "HNO3",
              "O3", "HNO2", "MPAN", "GLYX"]
HET_PANELS = ["SO2", "H2O2", "O3", "CH2O", "SO4", "HMS", "PSO4AQ", "OH",
              "BrNO3", "HOBr", "Br2", "HCl"]
PANELS = {"gas": GAS_PANELS, "het_phase2": HET_PANELS}

JULIA_COLOR = "#0072B2"        # blue = the frozen reference hue it is in
KPP_COLOR = "#D55E00"          # every existing comparison figure; vermillion
                               # = the new stack.  Dashed KPP is the secondary
                               # encoding where the gas-pair traces coincide
                               # (they nearly do — that is the finding).
LSTYLE = ["solid", "dashed"]
LABELS = ["ChemMechSim (Julia), frozen reference", "KPP 3.5.0 reference box (Fortran)"]

DELTA_HEADER = ["species", "side", "end_julia", "end_kpp", "ratio_kpp_julia"]
RANK_CAP = 30.0                # sort rank of an "infinite" deviation (ratio
                               # inf, or KPP exactly 0 while Julia > 0) —
                               # above any finite |log10 ratio| observed
TOP_TICK_FRAC = 0.88           # a decade label above this panel height
                               # merges into the title strip (see below)

# Figure-foot provenance — kept to SHORT single lines (tight-bbox rule).
NOTES = {
    "gas": [
        "two independent stacks on identical ICs/met/slot-J photolysis — "
        "KPP 3.5.0 Fortran box vs ChemMechSim (Julia); night = zenith > 90 deg",
        "end-state residuals ~1e-4 (O3 0.99992, OH 1.00028); the ATOL floor "
        "(x10 sensitivity 9.6e-5) + the slot-J table's %.6e floor share it",
    ],
    "het_phase2": [
        "gas box + het rows live through the REAL Fortran chain "
        "(ConvertAlkToEquiv -> SulfurAqChem -> SulfurCldChem -> SetStateHet) "
        "per 60 s tick; 6 aerosol educts re-pinned, HCl/HBr/H2O evolve",
        "O3 agrees ~1% through day 1, then the released-halogen trajectories "
        "bifurcate (KPP O3 min 5.9e8 @ 55.5 h vs Julia >= 8.5e11); documented "
        "K_CLD/K_MDL/HetDropChem input gaps; no gates",
    ],
}


_ELESS = re.compile(r"^([-+]?\d+\.\d*)([-+]\d{3})$")


def _es13(x):
    """float() on one Fortran ES13.6 field.  Straight float() covers the
    uppercase-E and leading-blank forms; the regex repairs the E-less
    three-digit-exponent form Fortran emits to stay within the width."""
    x = x.strip()
    try:
        return float(x)
    except ValueError:
        m = _ELESS.match(x)
        if m:
            return float(m.group(1) + "E" + m.group(2))
        raise


_KPP_CACHE = {}


def kpp_states_for(path):
    """Cached (t_hours, lowercase-name -> values [molec/cm3]) read of one
    KPP box_states.csv.  Values are ALREADY molec/cm3 — never fold NA here."""
    if path not in _KPP_CACHE:
        if not os.path.exists(path):
            sys.exit(f"missing KPP box output: {path} — run: "
                     f"bash kpp_reference_box/build_phase1.sh gas / het")
        with open(path) as f:
            rows = list(csv.reader(f))
        t = [float(r[0]) / 3600.0 for r in rows[1:]]
        data = {n.strip().lower(): [_es13(row[i]) for row in rows[1:]]
                for i, n in enumerate(rows[0][1:], start=1) if n.strip()}
        _KPP_CACHE[path] = (t, data)
    return _KPP_CACHE[path]


def load_pair(tag, kpp_csv, julia_ref):
    """(tag, t_hours, julia_states, kpp_states) with the shared-grid and
    panel presence contracts enforced — a missing input is never skipped."""
    got = states_for(*julia_ref)
    if got is None:
        sys.exit(f"missing frozen Julia reference: {julia_ref[0]}/{julia_ref[1]}")
    t_j, dj = got
    t_k, dk = kpp_states_for(kpp_csv)
    if not np.array_equal(np.asarray(t_j), np.asarray(t_k)):
        sys.exit(f"{tag}: the two runs do not share a time grid")
    for name in PANELS[tag]:
        key = name.lower()
        if key not in dj:
            sys.exit(f"{tag} figure: panel species {name} missing from the "
                     f"Julia reference side")
        if key not in dk:
            sys.exit(f"{tag} figure: panel species {name} missing from the "
                     f"KPP side ({kpp_csv})")
    return tag, t_j, dj, dk


def series(states, key):
    return np.asarray(states[key])


def draw_grid(axes, panels, t, dj, dk, bands, linear):
    """One two-trace comparison grid (Julia blue solid, KPP vermillion
    dashed).  Log-mode headroom / tick-clearance / floor-clipping follow the
    validated comparison-figure contract (plot_geoschem_1480_vs_1450)."""
    for letter, (ax, name) in enumerate(zip(axes.flat, panels)):
        key = name.lower()
        traces = [series(dj, key), series(dk, key)]
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        pos = np.concatenate([tr[tr > 0.0] for tr in traces])
        if pos.size == 0:                    # absent everywhere (only a
            lo, hi = 1e-2, 1e0               # missing-input guard; the
        else:                                # panel list guarantees signal)
            lo, hi = float(pos.min()), float(pos.max())
        if linear:
            ax.set_ylim(0.0, hi * 1.07)
            for tr, c, ls in zip(traces, [JULIA_COLOR, KPP_COLOR], LSTYLE):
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
            y0, y1 = ax.get_ylim()
            l0, l1 = math.log10(y0), math.log10(y1)
            ticks = [10.0 ** k for k in range(math.floor(l0), math.ceil(l1))
                     if (k - l0) / (l1 - l0) <= TOP_TICK_FRAC]
            if ticks:
                ax.set_yticks(ticks)
            for tr, c, ls in zip(traces, [JULIA_COLOR, KPP_COLOR], LSTYLE):
                ax.plot(t, np.clip(tr, y0, y1), color=c, lw=1.2, ls=ls)
        ax.set_xlim(0, DAYS * 24.0)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(name, loc="left", x=0.075, fontsize=8, pad=8)
        ax.text(-0.02, 1.03, chr(ord("a") + letter), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")


def finish_figure(fig, axes, stem, tag, bottom, hspace):
    """Shared finishing: axis labels, foot legend, provenance, QA, export."""
    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")

    fig.legend([plt.Line2D([], [], color=c, lw=1.2, ls=ls)
                for c, ls in zip([JULIA_COLOR, KPP_COLOR], LSTYLE)],
               LABELS,
               ncol=1, loc="lower center", bbox_to_anchor=(0.5, -0.005),
               fontsize=6.5, handlelength=1.9, columnspacing=1.5,
               labelspacing=0.35)
    fig.text(0.5, -0.030, NOTES[tag][0], ha="center", va="bottom",
             fontsize=6, color="0.25")
    fig.text(0.5, -0.058, NOTES[tag][1], ha="center", va="bottom",
             fontsize=6, color="0.25")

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


def _ratio(ej, ek):
    """KPP/Julia end-state ratio; Julia <= 0 with KPP > 0 reads as inf."""
    return ek / ej if ej > 0.0 else (math.inf if ek > 0.0 else 0.0)


def _rank(r, ej):
    """|log10 ratio| sort rank; an infinite deviation (either direction)
    caps at RANK_CAP, a both-sides-floor 0/0 row sinks to the bottom."""
    if 0.0 < r < math.inf:
        return abs(math.log10(r))
    if r == math.inf or (r == 0.0 and ej > 0.0):
        return RANK_CAP
    return -1.0


def cross_check_census(dj, dk):
    """The header-derived side sets must equal census.json's (Task-2 single
    source of truth) — drift here means the figure would compare against a
    different mechanism contract than the boxes were built from."""
    if not os.path.exists(CENSUS):
        sys.exit(f"missing {CENSUS} — run: bash kpp_reference_box/build_phase1.sh precompute")
    with open(CENSUS) as f:
        cen = json.load(f)
    yaml_only = {s.lower() for s in cen["yaml_only"]}
    kpp_only = {s.lower() for s in cen["kpp_only"]}
    got_yaml = {n for n in dj if n not in dk}
    got_kpp = {n for n in dk if n not in dj}
    if got_yaml != yaml_only or got_kpp != kpp_only:
        sys.exit(f"side sets disagree with census.json: "
                 f"yaml_only header={sorted(got_yaml)} census={sorted(yaml_only)}; "
                 f"kpp_only header={sorted(got_kpp)} census={sorted(kpp_only)}")
    if len(dk) != cen["nspec"]:
        sys.exit(f"KPP side has {len(dk)} species, census nspec = {cen['nspec']}")
    return len(yaml_only), len(kpp_only)


def write_delta_csv(tag, dj, dk):
    """The complete gap table for one pair: every species in either state
    vector, end-state (t = 96 h) concentrations + KPP/Julia ratios.  Both
    rows first (|log10 ratio| descending), then the single-side ledger
    species (alphabetical, one end column + empty ratio)."""
    path = os.path.join(ARTS, f"figure_kpp_vs_chemmechsim_{tag}_delta.csv")
    both = []
    for k in sorted(set(dj) & set(dk)):
        ej, ek = dj[k][-1], dk[k][-1]
        r = _ratio(ej, ek)
        both.append((_rank(r, ej), k, ej, ek, r))
    both.sort(key=lambda row: (-row[0], row[1]))
    yaml_only = sorted(n for n in dj if n not in dk)
    kpp_only = sorted(n for n in dk if n not in dj)

    def _fmt(x):
        return f"{x:.6e}" if math.isfinite(x) else "inf"

    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(DELTA_HEADER)
        for _, k, ej, ek, r in both:
            # 0/0 (both sides at the solver floor) has no ratio — empty,
            # same convention as the single-side rows
            ratio = _fmt(r) if not (ej <= 0.0 and ek <= 0.0) else ""
            w.writerow([k, "both", _fmt(ej), _fmt(ek), ratio])
        for k in yaml_only:
            w.writerow([k, "yaml_only", _fmt(dj[k][-1]), "", ""])
        for k in kpp_only:
            w.writerow([k, "kpp_only", "", _fmt(dk[k][-1]), ""])
    print("wrote", path,
          f"({len(both)} both + {len(yaml_only)} yaml_only + {len(kpp_only)} kpp_only rows)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--linear", action="store_true",
                    help="companion variants with linear y axes")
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

    loaded = [load_pair(*p) for p in PAIRS]
    ts, zen, _ = load_solar(SOLAR)
    bands = night_bands(ts, zen, days=DAYS)

    suffix = "_linear" if args.linear else ""
    for tag, t, dj, dk in loaded:
        fig, axes = plt.subplots(3, 4, figsize=(7.2, 5.1), sharex=True)
        draw_grid(axes, PANELS[tag], t, dj, dk, bands, args.linear)
        finish_figure(fig, axes,
                      os.path.join(ARTS, f"figure_kpp_vs_chemmechsim_{tag}{suffix}"),
                      tag, bottom=0.175, hspace=0.42)
        plt.close(fig)
        if not args.linear:      # variant-independent tables: log mode writes
            cross_check_census(dj, dk)
            write_delta_csv(tag, dj, dk)


if __name__ == "__main__":
    main()
