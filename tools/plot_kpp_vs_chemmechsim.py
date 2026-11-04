#!/usr/bin/env python3
"""Figures: the KPP reference box vs the frozen ChemMechSim (Julia)
references — the gas pair (Phase-1, unchanged), the het pair of the SAME
4-day TUV-x diurnal box, plus the complete end-state delta tables; --gap3
adds the Gap-3 three-trace het variant.

Figures, 3 x 4 panels each (two per default invocation, a third via --gap3):
  gas        the 12 headline gas-phase species (figure_geoschem_het_vs_gas set)
  het_phase2 the aqueous-sulfur 8 + halogen 4 species the het rows move, on
             the Phase-2 het rerun (2026-11-03): the box now drives the REAL
             Fortran het chain per 60 s tick (ConvertAlkToEquiv ->
             SulfurAqChem fills K_MT -> SulfurCldChem/SET_SO2 fills
             K_CLD/K_MDL -> SetStateHet owns State_Het), pins only the 6
             aerosol educts and leaves HCl/HBr/H2O to the evolving state —
             superseding Phase-1's K_CLD/K_MDL timeline playback + pin-9.
  het_gap3   the SAME het panels with a THIRD Julia trace — the Gap-3
             state-mode rerun (2026-11-03): the same 4-day box, het scenario
             derived from the LIVE box state per 60 s tick (statechain: H+
             ion balance -> pH, transition metals, chain-derived LWC,
             KaqHMS/KaqHMS2), closing the three Phase-2 K_CLD input gaps.
             --gap3 emits ONLY the het_gap3 outputs; the gas/het_phase2
             figures are never rewritten by the variant.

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
   in kpp_reference_box/README.md Phase-2, no thresholds or gates.  The
   gap3 variant MEASURES whether state-derived het inputs shrink that
   day-2+ divergence (day-1 O3 ratio ~1 is the regression check) —
   discovery metrics for threshold adjudication, no gates here either.
2. Evidence chain: one species per panel, two traces (three for gap3);
   the companion delta CSV (artifacts/) is the complete gap table — every
   species in either
   state vector, end-state values + KPP/Julia ratios, biggest movers first
   (|log10 ratio| descending), single-side ledger species after.  The
   gap3 delta CSV instead carries the named metric set the Gap-3 spec
   asks the user to adjudicate: O3 KPP/Julia ratio at 6/24/48/96 h,
   end-state ratios for O3/HMS/SO4/Br2/HCl/HBr/PSO4MP, BrO peak + peak
   time — each for BOTH Julia het traces so the phase2-vs-state shrink
   reads directly off the table.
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
        julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_state.csv
        (Gap-3 state-mode rerun, --gap3 only)
        kpp_reference_box/output/het_1480_deplete/box_states.csv (KPP hetd —
        finite-fuel deplete run, --deplete only)
        julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_deplete.csv
        (Julia deplete run, --deplete only)
        julia_runner/data/photolysis_solar_diurnal_geoschem.csv (night bands)
        kpp_reference_box/gen/census.json (side-set cross-check)
Output: julia_runner/output/figs/png/figure_kpp_vs_chemmechsim_{gas,het_phase2}{,_linear}.png
        (svg/pdf + alignment QA in figs/artifacts/)
        julia_runner/output/figs/artifacts/figure_kpp_vs_chemmechsim_{gas,het_phase2}_delta.csv
        --gap3: .../figure_kpp_vs_chemmechsim_het_gap3{,_linear}.png +
        .../figure_kpp_vs_chemmechsim_het_gap3_delta.csv (same layout)
        --deplete: .../figure_kpp_vs_chemmechsim_het_deplete{,_linear}.png +
        .../figure_kpp_vs_chemmechsim_het_deplete_delta.csv +
        .../figure_kpp_vs_chemmechsim_het_deplete_metrics.csv (verdict table)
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

# The Gap-3 variant (--gap3): the Phase-2 het KPP reference against BOTH
# Julia het runs — the frozen prescribed-scenario reference AND the
# state-mode rerun whose het scenario derives from the live box state per
# 60 s tick (statechain).  Same KPP side, same panels; the third trace is
# the deliverable evidence for whether state-derived inputs shrink the
# Phase-2 day-2+ divergence.
GAP3_KPP = os.path.join(BOX, "output", "het_1480_phase2", "box_states.csv")
GAP3_JULIA = [
    ("geoschem_fullchem_het_1480", "box_states_diurnal_het.csv"),
    ("geoschem_fullchem_het_1480", "box_states_diurnal_state.csv"),
]

# The deplete experiment (--deplete, 2026-11-03): BOTH stacks drop the
# infinite-fuel boundary condition — KPP mode `hetd` (pin only at t=0,
# ConvertEquivToAlk restored after every Integrate) and Julia mode
# `deplete` — testing whether finite halide/alkalinity fuel takes both
# boxes off the Phase-2 bifurcation knife-edge and the trajectories
# converge day-2+.  Fix ④ (2026-11-04) repoints the Julia side at the
# UNSTRIPPED variant (geoschem_fullchem_het_1480_unstripped,
# scripts/geoschem_het_freeze.py --keep-educts): the reservoirs are state
# REACTANTS and the ODE consumes them natively — same equations as the KPP
# box, no Euler bookkeeping (the 2026-11-03 Euler run
# geoschem_fullchem_het_1480/box_states_diurnal_deplete.csv remains on
# disk under output/data/geoschem_fullchem_het_1480/ for comparison).
DEPLETE_KPP = os.path.join(BOX, "output", "het_1480_deplete", "box_states.csv")
DEPLETE_JULIA = ("geoschem_fullchem_het_1480_unstripped",
                 "box_states_diurnal_deplete.csv")

# gas pair = the figure_geoschem_het_vs_gas 12; het pair = the aqueous 8
# (row 1-2) + halogen 4 (row 3).  Every panel species must exist on BOTH
# sides (checked loudly below) — nothing is silently skipped.
GAS_PANELS = ["OH", "HO2", "H2O2", "CH2O", "NO", "NO2", "N2O5", "HNO3",
              "O3", "HNO2", "MPAN", "GLYX"]
HET_PANELS = ["SO2", "H2O2", "O3", "CH2O", "SO4", "HMS", "PSO4AQ", "OH",
              "BrNO3", "HOBr", "Br2", "HCl"]
# deplete experiment: the halogen-activation block the knife-edge lived in
# (row 1-2: O3 + the bromine activation products; HBr/HCl the released gas
# educts) + the depleting fuel itself (row 2-3: BrSALA/BrSALC/SALACL/
# SALCCL) + the sulfur chain (SO2/HMS) the alkalinity collapse feeds.
DEPLETE_PANELS = ["O3", "BrO", "Br2", "HOBr",
                  "HBr", "HCl", "BrSALA", "BrSALC",
                  "SALACL", "SALCCL", "SO2", "HMS"]
PANELS = {"gas": GAS_PANELS, "het_phase2": HET_PANELS, "het_gap3": HET_PANELS,
          "het_deplete": DEPLETE_PANELS}

JULIA_COLOR = "#0072B2"        # blue = the frozen reference hue it is in
KPP_COLOR = "#D55E00"          # every existing comparison figure; vermillion
                               # = the new stack.  Dashed KPP is the secondary
                               # encoding where the gas-pair traces coincide
                               # (they nearly do — that is the finding).
STATE_COLOR = "#009E73"        # Okabe-Ito green (same palette family as the
                               # two above) = the Gap-3 state-derived Julia
                               # variant; dash-dot keeps it distinct from the
                               # blue solid it perturbs.
LSTYLE = ["solid", "dashed"]
LABELS = ["ChemMechSim (Julia), frozen reference", "KPP 3.5.0 reference box (Fortran)"]
GAP3_STYLES = [(JULIA_COLOR, "solid"), (STATE_COLOR, "dashdot"),
               (KPP_COLOR, "dashed")]
GAP3_LABELS = ["ChemMechSim (Julia), het prescribed (Phase-2 reference)",
               "ChemMechSim (Julia), state-derived inputs (Gap 3)",
               "KPP 3.5.0 reference box (Fortran, real het chain)"]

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
    "het_gap3": [
        "Gap 3: green = the same Julia box with het inputs derived from the "
        "live state per tick (statechain: H+ ion balance, metals, LWC, "
        "KaqHMS) closing the Phase-2 K_CLD input gaps",
        "discovery metrics, no gates — day-1 O3 ratio ~1 is the regression "
        "check, day-2+ divergence vs the Phase-2 pair reads off the "
        "het_gap3 delta CSV",
    ],
    "het_deplete": [
        "deplete experiment: BOTH stacks run the 6 aerosol educt reservoirs "
        "as finite fuel (KPP hetd — pin at t=0 only; Julia — seeded state + "
        "per-tick flux decrement, all prescribed educts read live)",
        "the Phase-2 infinite-halide-fuel knife-edge is gone on both sides; "
        "day-2+ O3/agreement reads off the het_deplete delta CSV (O3 ratio "
        "@ 6/24/48/96 h + fuel end states + BrO peak)",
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


def load_gap3():
    """(t, dj_het, dj_state, dk) for the Gap-3 triple — the Phase-2 KPP het
    reference against both Julia het runs.  Same contracts as load_pair
    (shared time grid, every panel species present on every side), plus the
    two Julia runs must carry the SAME species set: they solve the same
    mechanism, so a header drift would silently compare different vectors."""
    sides = []
    for julia_ref in GAP3_JULIA:
        got = states_for(*julia_ref)
        if got is None:
            which = "the state-mode rerun" if sides else "the het reference"
            sys.exit(f"missing Julia het run for the gap3 figure ({which}): "
                     f"{julia_ref[0]}/{julia_ref[1]} — run: "
                     "julia --project=<ChemMechSim> "
                     "julia_runner/drivers/het_box.jl "
                     "geoschem_fullchem_het_1480 4 rodas5p diurnal "
                     "<het|state>")
        sides.append(got)
    (t, dj_het), (t2, dj_state) = sides
    t_k, dk = kpp_states_for(GAP3_KPP)
    if not np.array_equal(np.asarray(t), np.asarray(t_k)):
        sys.exit("het_gap3: the Julia and KPP runs do not share a time grid")
    if not np.array_equal(np.asarray(t2), np.asarray(t)):
        sys.exit("het_gap3: the two Julia het runs do not share a time grid")
    if set(dj_state) != set(dj_het):
        sys.exit("het_gap3: the two Julia het runs disagree on species set "
                 f"({len(set(dj_state) ^ set(dj_het))} names differ)")
    for name in PANELS["het_gap3"]:
        for side, states in (("julia_het", dj_het), ("julia_state", dj_state),
                             ("kpp", dk)):
            if name.lower() not in states:
                sys.exit(f"het_gap3 figure: panel species {name} missing "
                         f"from the {side} side")
    return t, dj_het, dj_state, dk


def load_deplete():
    """(t, dj, dk) for the deplete pair — the KPP hetd run against the
    Julia deplete run.  Same contracts as load_pair (shared 10-min grid,
    every panel species present on both sides)."""
    got = states_for(*DEPLETE_JULIA)
    if got is None:
        sys.exit(f"missing Julia deplete run for the het_deplete figure: "
                 f"{DEPLETE_JULIA[0]}/{DEPLETE_JULIA[1]} — run: "
                 "julia --project=<ChemMechSim> "
                 "julia_runner/drivers/het_box.jl "
                 "geoschem_fullchem_het_1480_unstripped 4 rodas5p diurnal "
                 "deplete")
    t, dj = got
    t_k, dk = kpp_states_for(DEPLETE_KPP)
    if not np.array_equal(np.asarray(t), np.asarray(t_k)):
        sys.exit("het_deplete: the Julia and KPP runs do not share a time grid")
    for name in PANELS["het_deplete"]:
        for side, states in (("julia", dj), ("kpp", dk)):
            if name.lower() not in states:
                sys.exit(f"het_deplete figure: panel species {name} missing "
                         f"from the {side} side")
    return t, dj, dk


def draw_grid(axes, panels, t, states_list, bands, linear, styles):
    """One N-trace comparison grid — trace i drawn in styles[i] = (color,
    linestyle); the pair figures pass (Julia blue solid, KPP vermillion
    dashed), gap3 adds the state-derived green dash-dot between them.
    Log-mode headroom / tick-clearance / floor-clipping follow the
    validated comparison-figure contract (plot_geoschem_1480_vs_1450)."""
    for letter, (ax, name) in enumerate(zip(axes.flat, panels)):
        key = name.lower()
        traces = [series(d, key) for d in states_list]
        for h0, h1 in bands:
            ax.axvspan(h0, h1, color="0.92", zorder=0, lw=0, edgecolor="none")
        pos = np.concatenate([tr[tr > 0.0] for tr in traces])
        if pos.size == 0:                    # absent everywhere (only a
            lo, hi = 1e-2, 1e0               # missing-input guard; the
        else:                                # panel list guarantees signal)
            lo, hi = float(pos.min()), float(pos.max())
        if linear:
            ax.set_ylim(0.0, hi * 1.07)
            for tr, (c, ls) in zip(traces, styles):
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
            for tr, (c, ls) in zip(traces, styles):
                ax.plot(t, np.clip(tr, y0, y1), color=c, lw=1.2, ls=ls)
        ax.set_xlim(0, DAYS * 24.0)
        ax.set_xticks([0, 24, 48, 72, 96])
        ax.set_title(name, loc="left", x=0.075, fontsize=8, pad=8)
        ax.text(-0.02, 1.03, chr(ord("a") + letter), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")


def finish_figure(fig, axes, stem, tag, bottom, hspace, styles, labels):
    """Shared finishing: axis labels, foot legend, provenance, QA, export."""
    for ax in axes[-1]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Concentration (molec cm$^{-3}$)")

    fig.legend([plt.Line2D([], [], color=c, lw=1.2, ls=ls) for c, ls in styles],
               labels,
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


def _fmt(x):
    return f"{x:.6e}" if math.isfinite(x) else "inf"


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


# The Gap-3 named metric set (spec L3): O3 trajectory ratios, the end-state
# ratio panel species, BrO.  O3's end state IS its 96 h trajectory node, so
# one row carries both roles (labeled as such below).
GAP3_O3_HOURS = [6.0, 24.0, 48.0, 96.0]
GAP3_END_SPECIES = ["HMS", "SO4", "Br2", "HCl", "HBr", "PSO4MP"]
GAP3_METRIC_HEADER = ["metric", "kpp", "julia_het", "julia_state",
                      "ratio_kpp_het", "ratio_kpp_state"]


def _value_at(t, values, hours):
    """values at one listed hour — searchsorted with an on-grid assertion
    (the box saves on a 10-min grid, so every whole hour is an exact node;
    a miss means the grid contract broke and the metrics would be lies)."""
    i = int(np.searchsorted(np.asarray(t), hours))
    if i >= len(t) or abs(t[i] - hours) > 1e-9:
        sys.exit(f"het_gap3 metrics: t = {hours} h is not on the state grid")
    return float(values[i])


def write_gap3_delta_csv(t, dj_het, dj_state, dk):
    """The named Gap-3 metric table the spec asks the user to adjudicate:
    O3 KPP/Julia ratio at 6/24/48/96 h, end-state (t = 96 h) ratios for
    O3/HMS/SO4/Br2/HCl/HBr/PSO4MP, and the BrO peak + peak time — every
    metric against BOTH Julia het traces, so ratio_kpp_het is the Phase-2
    pair this variant measures against and ratio_kpp_state the Gap-3
    question (does state-derived input shrink the day-2+ divergence).
    Concentration columns are molec/cm3 (both loaders' native output);
    BrO peak rows carry no ratio — the three peaks sit at different times,
    a peak-value ratio would read as a timing verdict it is not."""
    path = os.path.join(ARTS, "figure_kpp_vs_chemmechsim_het_gap3_delta.csv")
    rows = []

    def add_at(metric, key, hours):
        ek = _value_at(t, dk[key], hours)
        eh = _value_at(t, dj_het[key], hours)
        es = _value_at(t, dj_state[key], hours)
        rows.append([metric, _fmt(ek), _fmt(eh), _fmt(es),
                     _fmt(_ratio(eh, ek)), _fmt(_ratio(es, ek))])

    def add_end(metric, key):
        ek, eh, es = dk[key][-1], dj_het[key][-1], dj_state[key][-1]
        rows.append([metric, _fmt(ek), _fmt(eh), _fmt(es),
                     _fmt(_ratio(eh, ek)), _fmt(_ratio(es, ek))])

    for hours in GAP3_O3_HOURS:
        label = f"O3 ratio @ {hours:g} h"
        if hours == GAP3_O3_HOURS[-1]:
            label += " (end state)"
        add_at(label, "o3", hours)
    for name in GAP3_END_SPECIES:
        add_end(f"end-state {name} (96 h)", name.lower())

    peaks, times = [], []
    for states in (dk, dj_het, dj_state):
        v = series(states, "bro")
        peaks.append(float(np.max(v)))
        times.append(float(t[int(np.argmax(v))]))
    rows.append(["BrO peak (molec/cm3)"] + [_fmt(p) for p in peaks] + ["", ""])
    rows.append(["BrO peak time (h)"] + [f"{x:.4g}" for x in times] + ["", ""])

    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(GAP3_METRIC_HEADER)
        w.writerows(rows)
    print("wrote", path, f"({len(rows)} metric rows)")


# The deplete-experiment metric set: the Phase-2 divergence verdict re-read
# on the finite-fuel pair — O3 trajectory ratios (the Phase-2 crash is the
# phenomenon the fuel removal must remove), the fuel end states (did both
# sides burn the same reservoir), the activation end states, BrO peak.
DEPLETE_END_FUEL = ["BrSALA", "BrSALC", "SALACL", "SALCCL", "SALAAL", "SALCAL"]
DEPLETE_END_ACT = ["Br2", "HOBr", "HBr", "HCl", "SO2", "HMS"]


def write_deplete_delta_csv(t, dj, dk):
    """KPP hetd vs Julia deplete: O3 KPP/Julia ratio at 6/24/48/96 h, the
    fuel + activation end states, and the BrO peak/time — the knife-edge
    experiment's verdict table (converged day-2+ or not)."""
    path = os.path.join(ARTS, "figure_kpp_vs_chemmechsim_het_deplete_metrics.csv")
    rows = []
    for hours in GAP3_O3_HOURS:
        label = f"O3 ratio @ {hours:g} h"
        if hours == GAP3_O3_HOURS[-1]:
            label += " (end state)"
        ek = _value_at(t, dk["o3"], hours)
        ej = _value_at(t, dj["o3"], hours)
        rows.append([label, _fmt(ek), _fmt(ej), _fmt(_ratio(ej, ek))])
    for name in DEPLETE_END_FUEL + DEPLETE_END_ACT:
        ek, ej = dk[name.lower()][-1], dj[name.lower()][-1]
        rows.append([f"end-state {name} (96 h)", _fmt(ek), _fmt(ej),
                     _fmt(_ratio(ej, ek))])
    peaks, times = [], []
    for states in (dk, dj):
        v = series(states, "bro")
        peaks.append(float(np.max(v)))
        times.append(float(t[int(np.argmax(v))]))
    rows.append(["BrO peak (molec/cm3)"] + [_fmt(p) for p in peaks] + [""])
    rows.append(["BrO peak time (h)"] + [f"{x:.4g}" for x in times] + [""])

    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "kpp_hetd", "julia_deplete", "ratio_kpp_julia"])
        w.writerows(rows)
    print("wrote", path, f"({len(rows)} metric rows)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--linear", action="store_true",
                    help="companion variants with linear y axes")
    ap.add_argument("--gap3", action="store_true",
                    help="Gap-3 three-trace het variant: the Phase-2 KPP "
                         "reference against BOTH Julia het runs (prescribed "
                         "scenario + state-derived inputs).  Emits ONLY the "
                         "het_gap3 outputs — the gas/het_phase2 figures are "
                         "never rewritten by this variant")
    ap.add_argument("--deplete", action="store_true",
                    help="deplete-experiment variant: KPP hetd (finite-fuel "
                         "reference) vs the Julia deplete run (seeded "
                         "reservoirs + per-tick flux decrement).  Emits "
                         "ONLY the het_deplete outputs")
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

    ts, zen, _ = load_solar(SOLAR)
    bands = night_bands(ts, zen, days=DAYS)
    suffix = "_linear" if args.linear else ""

    if args.gap3:                # the variant never touches the pair outputs
        t, dj_het, dj_state, dk = load_gap3()
        fig, axes = plt.subplots(3, 4, figsize=(7.2, 5.1), sharex=True)
        draw_grid(axes, PANELS["het_gap3"], t, [dj_het, dj_state, dk],
                  bands, args.linear, GAP3_STYLES)
        finish_figure(fig, axes,
                      os.path.join(ARTS, "figure_kpp_vs_chemmechsim_het_gap3" + suffix),
                      "het_gap3", bottom=0.175, hspace=0.42,
                      styles=GAP3_STYLES, labels=GAP3_LABELS)
        plt.close(fig)
        if not args.linear:      # variant-independent tables: log mode writes
            cross_check_census(dj_het, dk)
            write_gap3_delta_csv(t, dj_het, dj_state, dk)
        return

    if args.deplete:             # same isolation rule as --gap3
        t, dj, dk = load_deplete()
        fig, axes = plt.subplots(3, 4, figsize=(7.2, 5.1), sharex=True)
        draw_grid(axes, PANELS["het_deplete"], t, [dj, dk], bands,
                  args.linear, list(zip([JULIA_COLOR, KPP_COLOR], LSTYLE)))
        finish_figure(fig, axes,
                      os.path.join(ARTS, "figure_kpp_vs_chemmechsim_het_deplete" + suffix),
                      "het_deplete", bottom=0.175, hspace=0.42,
                      styles=list(zip([JULIA_COLOR, KPP_COLOR], LSTYLE)),
                      labels=["ChemMechSim (Julia), depletable reservoirs",
                              "KPP 3.5.0 reference box (Fortran), depletable reservoirs"])
        plt.close(fig)
        if not args.linear:
            cross_check_census(dj, dk)
            write_delta_csv("het_deplete", dj, dk)
            write_deplete_delta_csv(t, dj, dk)
        return

    loaded = [load_pair(*p) for p in PAIRS]
    for tag, t, dj, dk in loaded:
        fig, axes = plt.subplots(3, 4, figsize=(7.2, 5.1), sharex=True)
        draw_grid(axes, PANELS[tag], t, [dj, dk], bands, args.linear,
                  list(zip([JULIA_COLOR, KPP_COLOR], LSTYLE)))
        finish_figure(fig, axes,
                      os.path.join(ARTS, f"figure_kpp_vs_chemmechsim_{tag}{suffix}"),
                      tag, bottom=0.175, hspace=0.42,
                      styles=list(zip([JULIA_COLOR, KPP_COLOR], LSTYLE)),
                      labels=LABELS)
        plt.close(fig)
        if not args.linear:      # variant-independent tables: log mode writes
            cross_check_census(dj, dk)
            write_delta_csv(tag, dj, dk)


if __name__ == "__main__":
    main()
