#!/usr/bin/env python3
"""Plot FIXCIT simulation comparison across multiple mechanisms.

Usage:
    python plot_comparison.py
    python plot_comparison.py --mechs ch3ono fzj fzj_cit noisom
"""

import sys
import argparse
from pathlib import Path

RUNNER_DIR = Path(__file__).resolve().parents[3]  # = cantera_runner (cantera_sim/custom_rates)
sys.path.insert(0, str(RUNNER_DIR))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv

M_AIR = 2.461e19  # molec/cm3

# Species panels: (obs_key, sim_col, ylabel)
SPECIES_PANELS = [
    ("isoprene", "C5H8",          "Isoprene (ppbv)"),
    ("hcho",     "HCHO",          "HCHO (ppbv)"),
    ("iepox",    "IEPOX_sum",     "IEPOX (ppbv)"),
    ("isopooh",  "ISOPOOH_sum",   "ISOPOOH (ppbv)"),
    ("macr",     "MACR",          "MACR (ppbv)"),
    ("mvk",      "MVK",           "MVK (ppbv)"),
    ("hac",      "ACETOL",        "HAC (ppbv)"),
    ("oh",       "OH",            "OH (pptv)"),
    ("ho2",      "HO2",           "HO$_2$ (pptv)"),
    ("no",       "NO",            "NO (ppbv)"),
    ("no2",      "NO2",           "NO$_2$ (ppbv)"),
    ("o3",       "O3",            "O$_3$ (ppbv)"),
    ("h2o2",     "H2O2",          "H$_2$O$_2$ (pptv)"),
    ("ch3ono",   "CH3ONO",        "CH$_3$ONO (ppbv)"),
]

SPECIES_UNITS = {"oh": "pptv", "ho2": "pptv", "h2o2": "pptv"}

MECH_STYLES = {
    "ch3ono": {"color": "#1f77b4", "label": "MCM (base)", "lw": 1.5, "ls": "-"},
    "fzj":    {"color": "#ff7f0e", "label": "FZJ (M3)",   "lw": 1.5, "ls": "-"},
    "fzj_cit":{"color": "#2ca02c", "label": "FZJ_CIT (M1)", "lw": 1.5, "ls": "-"},
    "noisom": {"color": "#d62728", "label": "NoIsom (M0)", "lw": 1.5, "ls": "--"},
}


def _get_unit(obs_key):
    return SPECIES_UNITS.get(obs_key, "ppbv")


def _convert_sim(conc, unit):
    if unit == "pptv":
        return conc / M_AIR * 1e12
    return conc / M_AIR * 1e9


def load_simulation(sim_csv, doy_start):
    df = pd.read_csv(sim_csv)
    df["doy"] = doy_start + df["time"] / 86400.0
    # Summed species
    iepox_cols = [c for c in ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"] if c in df.columns]
    df["IEPOX_sum"] = df[iepox_cols].sum(axis=1)
    isopooh_cols = [c for c in ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
                    if c in df.columns]
    df["ISOPOOH_sum"] = df[isopooh_cols].sum(axis=1)
    return df


def plot_comparison(obs_data, sim_data, doy_start, doy_end, mechs, output_path):
    """Plot species comparison across multiple mechanisms."""
    n = len(SPECIES_PANELS)
    ncols = 2
    nrows = (n + 1) // ncols

    fig, axes = plt.subplots(nrows, ncols, figsize=(13, 2.4 * nrows),
                              sharex=True, squeeze=False)

    for i, (obs_key, sim_col, ylabel) in enumerate(SPECIES_PANELS):
        ax = axes[i // ncols][i % ncols]
        unit = _get_unit(obs_key)
        letter = "abcdefghijklmn"[i]

        # Observation (gray scatter)
        if obs_key in obs_data:
            df_o = obs_data[obs_key]
            mask = (df_o["doy"] >= doy_start - 0.01) & (df_o["doy"] <= doy_end + 0.01)
            vals = df_o.loc[mask]
            ax.scatter(vals["doy"], vals["value"], c="gray", s=3, alpha=0.4, label="Obs", zorder=1)

        # Simulations (colored lines)
        for mech in mechs:
            if mech not in sim_data:
                continue
            df_sim = sim_data[mech]
            style = MECH_STYLES.get(mech, {"color": "black", "label": mech, "lw": 1.5, "ls": "-"})
            if sim_col in df_sim.columns:
                sim_values = _convert_sim(df_sim[sim_col], unit)
                ax.plot(df_sim["doy"], sim_values,
                        color=style["color"], lw=style["lw"], ls=style["ls"],
                        label=style["label"], zorder=2)

        # Y-limits from all data
        all_vals = []
        if obs_key in obs_data:
            mask = (obs_data[obs_key]["doy"] >= doy_start - 0.01) & (obs_data[obs_key]["doy"] <= doy_end + 0.01)
            all_vals.append(obs_data[obs_key].loc[mask, "value"].dropna())
        for mech in mechs:
            if mech in sim_data and sim_col in sim_data[mech].columns:
                all_vals.append(_convert_sim(sim_data[mech][sim_col], unit).dropna())
        if all_vals:
            combined = pd.concat(all_vals)
            lo = combined.quantile(0.01)
            hi = combined.quantile(0.99)
            span = hi - lo if hi > lo else abs(hi) * 0.1 or 1.0
            ax.set_ylim(lo - 0.05 * span, hi + 0.08 * span)

        ax.set_title(f"({letter}) {ylabel}", loc="left", fontsize=9)
        ax.set_ylabel(ylabel, fontsize=8)
        ax.set_xlim(doy_start, doy_end)
        ax.tick_params(labelsize=7)
        ax.grid(True, linestyle="--", alpha=0.3)

        if i == 0:
            ax.legend(loc="upper right", fontsize=6, ncol=2)

    for col in range(ncols):
        axes[nrows - 1][col].set_xlabel("Day of year", fontsize=8)

    mech_labels = ", ".join(MECH_STYLES[m]["label"] for m in mechs if m in MECH_STYLES)
    fig.suptitle(
        f"FIXCIT d789025 Exp 14  |  Obs (gray) vs Simulations  |  {mech_labels}",
        fontsize=11, fontweight="bold", y=0.995,
    )
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Saved: {output_path}")


def main():
    parser = argparse.ArgumentParser(description="Plot mechanism comparison")
    parser.add_argument(
        "--mechs", nargs="+", default=["ch3ono", "fzj", "fzj_cit", "noisom"],
        help="Mechanisms to compare"
    )
    parser.add_argument(
        "--output", default=None,
        help="Output PNG path"
    )
    args = parser.parse_args()

    print("Loading observational data...")
    obs_data = load_from_wide_csv()

    bounds = get_experiment_bounds_from_csv()
    doy_start, doy_end = bounds[14 - 1]

    # Load simulation data
    sim_data = {}
    results_dir = Path(__file__).resolve().parent.parent / "results"
    for mech in args.mechs:
        sim_dir = results_dir / f"sim_{mech}"
        csv_path = sim_dir / "selected_species_concentrations.csv"
        if csv_path.exists():
            print(f"  Loading {mech}: {csv_path}")
            sim_data[mech] = load_simulation(csv_path, doy_start)
        else:
            print(f"  WARNING: {csv_path} not found, skipping {mech}")

    if not sim_data:
        print("No simulation data found. Run simulations first.")
        return

    if args.output:
        output_path = Path(args.output)
    else:
        mech_str = "_".join(args.mechs)
        output_path = results_dir / f"comparison_{mech_str}.png"

    output_path.parent.mkdir(parents=True, exist_ok=True)

    print("Plotting comparison...")
    plot_comparison(obs_data, sim_data, doy_start, doy_end, args.mechs, str(output_path))


if __name__ == "__main__":
    main()
