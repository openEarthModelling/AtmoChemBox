#!/usr/bin/env python3
"""Figure 3, the Chapman + NOx verification (Sect. 3.2): the panels (a) to (d).

    PYTHONPATH=. python AtmoCantera_v1.0_GMD/scripts/fig3.py [--data DIR] [--out DIR]

DATA is the output directory of cantera_runner/examples/small_strato/run_all.sh
(default data/stratospheric/ of this package). The script writes the table each
panel plots to OUT/source_data/ and the panels to OUT/figures/ (default
regenerated/).
"""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cantera_runner.cantera_sim.config import ENVIRONMENT_FILE, OUTPUT_FILES
from cantera_runner.examples.small_strato import case
from cantera_runner.examples.small_strato.analysis import (
    DAYTIME_SUN_MIN, ensemble_terminal_error, leighton_ratio)

PAPER = Path(__file__).resolve().parents[1]
SEC_PER_DAY = 86400.0


# Style of the four panels, applied alike to (a) to (d): one palette in which each
# colour keeps its meaning (blue is a simulated quantity or NO, red the analytical
# reference or NO2, green O3, grey the ensemble, the night shading and the
# annotations); text that stays editable in the PDF and SVG files; top and right
# spines removed; single-column journal width (about 89 mm).
COLORS = {
    "sim":   "#0F4D92",   # blue_main: simulated series / NO
    "ref":   "#B64342",   # red_strong: analytical reference / NO2
    "o3":    "#2E8B57",   # readable green: O3 signature line
    "ens":   "#3775BA",   # blue_secondary: ensemble traces (panel (a))
    "night": "#CFCECE",   # neutral_light: night shading
    "txt":   "#272727",   # neutral_black: annotations
}

# Single-column journal width (89 mm ≈ 3.5 in)
COL_W = 3.5
COL_H = COL_W * 0.74     # ~65 mm, single-panel aspect


def apply_style(font_size: int = 8):
    """Set the rcParams of the panels; call it once, before creating any axes."""
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "font.size": font_size,
        "axes.labelsize": font_size,
        "axes.titlesize": font_size,
        "xtick.labelsize": font_size - 1,
        "ytick.labelsize": font_size - 1,
        "legend.fontsize": font_size - 1,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "pdf.fonttype": 42,      # editable TrueType text in PDF
        "ps.fonttype": 42,
        "svg.fonttype": "none",  # editable <text> in SVG
        "savefig.dpi": 600,
        "figure.dpi": 120,
    })


def shade_night(ax, t, is_night=None, alpha: float = 0.35):
    """Shade night windows (outside 06:00–18:00 local) behind the curve.

    Full vertical extent via the x-axis transform. If `is_night` is given
    (e.g. from a `daytime` column), it overrides the time-of-day rule.
    """
    t = np.asarray(t, dtype=float)
    if is_night is None:
        hour = (t * 24.0) % 24.0
        is_night = (hour < 6.0) | (hour > 18.0)
    ax.fill_between(t, 0, 1, where=np.asarray(is_night, dtype=bool),
                    color=COLORS["night"], alpha=alpha,
                    transform=ax.get_xaxis_transform(),
                    linewidth=0, step="mid")


def save_fig(fig, name: str, out_dir):
    """Save figure as PDF (primary) + PNG (preview) + SVG (editable)."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(out / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


def panel_tables(data: Path) -> dict[str, pd.DataFrame]:
    """The table each panel plots, from the output directory of the Chapman + NOx runs."""
    ens = pd.read_csv(data / case.ENSEMBLE / case.ENSEMBLE_TABLE)
    species = pd.read_csv(data / case.FULL_DIURNAL / OUTPUT_FILES["all_species"])
    environment = pd.read_csv(data / case.FULL_DIURNAL / ENVIRONMENT_FILE)
    leighton = pd.merge(species, environment[["time", "sun"]], on="time", how="inner")
    t = leighton["time"].values / SEC_PER_DAY
    sun = leighton["sun"].values
    return {
        "a": ens,
        "b": pd.DataFrame({
            "time_days": t,
            "sun": sun,
            "R_sim": (leighton["NO2"] / leighton["NO"]).values,
            "R_Lei": leighton_ratio(leighton["O3"].values, leighton["O"].values, sun),
            "daytime": (sun >= DAYTIME_SUN_MIN).astype(int),
        }),
        "c": pd.DataFrame({"time_days": species["time"].values / SEC_PER_DAY, "O3": species["O3"].values}),
        "d": pd.DataFrame({"time_days": species["time"].values / SEC_PER_DAY,
                           "NO": species["NO"].values, "NO2": species["NO2"].values}),
    }


def panel_a(df: pd.DataFrame, out: Path):
    """Panel (a). Pure-Chapman steady-state convergence (constant SUN).

Claim: the Cantera integration of the pure-Chapman cycle converges, from 20
widely-spread initial [O3], to the analytical steady state
[O3]ss = SUN * sqrt(k1*k2*[O2]^2 / (k3*k4)).

Design: log y is required because the initial values span orders of magnitude;
the 20 runs are a single ensemble (one neutral-blue family, not 20 colours);
the analytical [O3]ss is the hero reference (red dashed) with the convergence
error reported in-panel.
"""
    apply_style()

    t = df["time_days"].to_numpy()
    runs = [c for c in df.columns if c.startswith("run_")]
    O3_ss = float(df["O3_ss"].iloc[0])

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    for c in runs:
        ax.plot(t, df[c].to_numpy(), color=COLORS["ens"], alpha=0.45, lw=0.7)
    ax.axhline(O3_ss, color=COLORS["ref"], ls="--", lw=1.2,
               label=r"analytical $[\mathrm{O_3}]_{ss}$")

    ax.set_yscale("log")
    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"$[\mathrm{O_3}]$ (molec cm$^{-3}$)")
    ax.set_xlim(0, t[-1])
    ax.set_xticks(np.arange(0, t[-1] + 1, 5))
    ax.legend(loc="lower right")

    rel = ensemble_terminal_error(df)
    ax.text(0.98, 0.98,
            f"n = {len(runs)} initial values\n"
            rf"analytical $[\mathrm{{O_3}}]_{{ss}}$ = {O3_ss:.2e}" + " molec cm$^{-3}$\n"
            f"max rel. err. = {rel.max() * 100:.2f}%\n"
            f"median = {np.median(rel) * 100:.2f}%",
            transform=ax.transAxes, va="top", ha="right", fontsize=6.5,
            color=COLORS["txt"],
            bbox=dict(boxstyle="round,pad=0.3", fc="white",
                      ec=COLORS["night"], lw=0.6, alpha=0.9))

    fig.tight_layout()
    save_fig(fig, "Fig3a_chapman_steady_state", out)
    print(f"Fig3a: n={len(runs)}  [O3]ss={O3_ss:.3e}  "
          f"max rel err {rel.max() * 100:.3f}%  median {np.median(rel) * 100:.3f}%")


def panel_b(df: pd.DataFrame, out: Path):
    """Panel (b). Diurnal [NO]/[NO2] and its analytical prediction (continuous).

Claim: over a 20-day diurnal cycle the simulated [NO]/[NO2] tracks the
analytical prediction (k9[O] + J_NO2)/(k8[O3]), the reciprocal of the Leighton
ratio, peaking at midday and collapsing to ~0 at night, validating
NOx-photolysis coupling.

Why the reciprocal: [NO]/[NO2] is bounded and varies smoothly with sunlight, so
the full diurnal trace is a continuous sequence of bells (midday peak ~6) that
fall to ~0 at night, unlike [NO2]/[NO], which diverges as SUN -> 0.

Continuity: 1/R_sim = NO/NO2 is clean and finite at every timestep (NO is never
exactly zero in the data), so the simulated curve is continuous across all 20
days. 1/R_Lei -> 0 at night (numerator -> 0); tiny negative numerical noise from
the divergent raw R_Lei is clipped to 0. The agreement metric is reported over
daytime only (sun >= 0.1), where the comparison is meaningful.

Design: night bands shaded for reference; sim (blue solid) vs analytical
(red dashed); linear y with compact data-driven upper limit.
"""
    apply_style()

    t = df["time_days"].to_numpy()
    sun = df["sun"].to_numpy()
    day = sun >= 0.1  # for the agreement metric + night shading only

    # Continuous [NO]/[NO2] over the FULL cycle (no masking):
    #   1/R_sim = NO/NO2 is clean everywhere and -> 0 at night (NO -> 0).
    #   1/R_Lei -> 0 at night; clip tiny negative numerical noise to 0.
    inv_sim = 1.0 / df["R_sim"].to_numpy()
    inv_lei = np.maximum(1.0 / df["R_Lei"].to_numpy(), 0.0)

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    shade_night(ax, t, is_night=~day)
    ax.plot(t, inv_sim, color=COLORS["sim"], lw=1.0,
            label="simulated")
    ax.plot(t, inv_lei, color=COLORS["ref"], ls="--", lw=1.0,
            label="analytical")

    ax.set_ylim(0, max(inv_sim.max(), inv_lei.max()) * 1.02)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"$[\mathrm{NO}]/[\mathrm{NO_2}]$")
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks(np.arange(0, np.ceil(t[-1]) + 1, 2))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99),
              ncol=2, handlelength=1.6, columnspacing=1.0,
              handletextpad=0.45, borderaxespad=0.05)

    # Agreement metric: daytime only (meaningful comparison region).
    denom = np.where(day & (inv_lei > 0), inv_lei, np.nan)
    rel = np.abs(inv_sim - inv_lei) / denom
    fig.tight_layout()
    save_fig(fig, "Fig3b_leighton_ratio", out)
    print(f"Fig3b ([NO]/[NO2], continuous): daytime mean |rel err| "
          f"{np.nanmean(rel) * 100:.2f}%  median {np.nanmedian(rel) * 100:.2f}%  "
          f"max {np.nanmax(rel) * 100:.2f}%")


def panel_c(df: pd.DataFrame, out: Path):
    """Panel (c). Diurnal O3 over 20 days (linear axis).

Claim: O3 shows a clean diurnal rhythm with gradual multi-day drift, evidencing
stable long-term diurnal integration of the converted mechanism.

Design: single signature series (green); night bands shaded to frame the
diurnal oscillation; linear y because the diurnal swing is modest versus the
mean.
"""
    apply_style()

    t = df["time_days"].to_numpy()
    O3 = df["O3"].to_numpy()

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    shade_night(ax, t)
    ax.plot(t, O3, color=COLORS["o3"], lw=1.0, label=r"$\mathrm{O_3}$")

    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"$[\mathrm{O_3}]$ (molec cm$^{-3}$)")
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks(np.arange(0, np.ceil(t[-1]) + 1, 2))
    ax.legend(loc="lower right")

    fig.tight_layout()
    save_fig(fig, "Fig3c_o3_diurnal", out)
    print(f"Fig3c: O3 {O3.min():.3e} -> {O3.max():.3e} molec cm-3 over {t[-1]:.1f} d")


def panel_d(df: pd.DataFrame, out: Path):
    """Panel (d). Diurnal NO + NO2 over 20 days (linear axis, consistent with panel (c)).

Claim: NO and NO2 cycle in anti-phase: NO peaks at midday via NO2 photolysis
and NO2 rebuilds at night, confirming correct NOx photochemistry.

Design: linear y (like panel (c)); two series (NO solid blue, NO2 dashed red for
grayscale readability); night bands shaded. NO collapses toward zero at night
(no photolytic NO source) and is read directly on the linear axis.
"""
    apply_style()

    t = df["time_days"].to_numpy()
    NO, NO2 = df["NO"].to_numpy(), df["NO2"].to_numpy()

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    shade_night(ax, t)
    ax.plot(t, NO, color=COLORS["sim"], lw=1.0, label=r"$\mathrm{NO}$")
    ax.plot(t, NO2, color=COLORS["ref"], ls="--", lw=1.0,
            label=r"$\mathrm{NO_2}$")

    ax.set_ylim(0, max(NO.max(), NO2.max()) * 1.10)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"Concentration (molec cm$^{-3}$)")
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks(np.arange(0, np.ceil(t[-1]) + 1, 2))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99),
              ncol=2, handlelength=1.8, columnspacing=1.4,
              handletextpad=0.5, borderaxespad=0.05, fontsize=7)

    fig.tight_layout()
    save_fig(fig, "Fig3d_nox_diurnal", out)
    print(f"Fig3d: NO {df['NO'].min():.2e}-{df['NO'].max():.2e}  "
          f"NO2 {df['NO2'].min():.2e}-{df['NO2'].max():.2e}")


PANELS = {"a": ("chapman_steady_state", panel_a), "b": ("leighton_ratio", panel_b),
          "c": ("o3_diurnal", panel_c), "d": ("nox_diurnal", panel_d)}


def make(out: Path, data: Path):
    """Write the four tables to OUT/source_data and the panels to OUT/figures."""
    out = Path(out)
    source, figures = out / "source_data", out / "figures"
    source.mkdir(parents=True, exist_ok=True)
    tables = panel_tables(Path(data))
    for letter, (name, draw) in PANELS.items():
        table = source / f"fig3{letter}_{name}.csv"
        tables[letter].to_csv(table, index=False)
        draw(pd.read_csv(table), figures)
    print(f"Figure 3 -> {figures}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=PAPER / "data" / "stratospheric",
                        help="Output of cantera_runner/examples/small_strato/run_all.sh")
    parser.add_argument("--out", type=Path, default=PAPER / "regenerated", help="Directory for source_data/ and figures/")
    args = parser.parse_args()
    make(args.out, args.data)


if __name__ == "__main__":
    main()
