#!/usr/bin/env python3
"""Compare per_step vs init_only mode for FIXCIT simulations."""

import sys
from pathlib import Path

RUNNER_DIR = Path(__file__).resolve().parents[3]  # = cantera_runner (cantera_sim/custom_rates)
sys.path.insert(0, str(RUNNER_DIR))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv

M_AIR = 2.461e19  # molec/cm3


def load_sim(sim_dir, doy_start):
    csv = Path(sim_dir) / "selected_species_concentrations.csv"
    df = pd.read_csv(csv)
    df["doy"] = doy_start + df["time"] / 86400.0
    iepox_cols = [c for c in ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"] if c in df.columns]
    df["IEPOX_sum"] = df[iepox_cols].sum(axis=1)
    isopooh_cols = [c for c in ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
                    if c in df.columns]
    df["ISOPOOH_sum"] = df[isopooh_cols].sum(axis=1)
    return df


def to_ppbv(conc):
    return conc / M_AIR * 1e9


def to_pptv(conc):
    return conc / M_AIR * 1e12


def main():
    results_dir = Path(__file__).resolve().parent.parent / "results"
    obs_data = load_from_wide_csv()
    bounds = get_experiment_bounds_from_csv()
    doy_start, doy_end = bounds[14 - 1]

    configs = [
        ("MCM per_step",   results_dir / "sim_ch3ono",        "#1f77b4", "-"),
        ("MCM init_only",  results_dir / "sim_ch3ono_initonly", "#d62728", "-"),
        ("FZJ per_step",   results_dir / "sim_fzj",            "#ff7f0e", "-"),
        ("FZJ init_only",  results_dir / "sim_fzj_initonly",    "#9467bd", "-"),
    ]

    sims = {}
    for label, path, color, ls in configs:
        if (path / "selected_species_concentrations.csv").exists():
            sims[label] = load_sim(path, doy_start)
            print(f"Loaded: {label}")
        else:
            print(f"Missing: {label} ({path})")

    if not sims:
        print("No simulation data found.")
        return

    # Key species to compare
    panels = [
        ("iepox",    "IEPOX_sum",     "IEPOX (ppbv)"),
        ("isopooh",  "ISOPOOH_sum",   "ISOPOOH (ppbv)"),
        ("isoprene", "C5H8",          "Isoprene (ppbv)"),
        ("hcho",     "HCHO",          "HCHO (ppbv)"),
        ("macr",     "MACR",          "MACR (ppbv)"),
        ("mvk",      "MVK",           "MVK (ppbv)"),
        ("oh",       "OH",            "OH (pptv)"),
        ("ho2",      "HO2",           "HO$_2$ (pptv)"),
        ("no",       "NO",            "NO (ppbv)"),
        ("no2",      "NO2",           "NO$_2$ (ppbv)"),
    ]

    n = len(panels)
    ncols = 2
    nrows = (n + 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(13, 2.5 * nrows),
                              sharex=True, squeeze=False)

    for i, (obs_key, sim_col, ylabel) in enumerate(panels):
        ax = axes[i // ncols][i % ncols]
        unit = "pptv" if obs_key in ("oh", "ho2", "h2o2") else "ppbv"
        conv = to_pptv if unit == "pptv" else to_ppbv
        letter = "abcdefghij"[i]

        # Observations
        if obs_key in obs_data:
            df_o = obs_data[obs_key]
            mask = (df_o["doy"] >= doy_start - 0.01) & (df_o["doy"] <= doy_end + 0.01)
            vals = df_o.loc[mask]
            ax.scatter(vals["doy"], vals["value"], c="gray", s=3, alpha=0.4, label="Obs", zorder=1)

        # Simulations
        for label, path, color, ls in configs:
            if label not in sims:
                continue
            df = sims[label]
            if sim_col in df.columns:
                ax.plot(df["doy"], conv(df[sim_col]), color=color, lw=1.5,
                        ls=ls, label=label, zorder=2)

        ax.set_title(f"({letter}) {ylabel}", loc="left", fontsize=9)
        ax.set_ylabel(ylabel, fontsize=8)
        ax.set_xlim(doy_start, doy_end)
        ax.tick_params(labelsize=7)
        ax.grid(True, linestyle="--", alpha=0.3)
        if i == 0:
            ax.legend(loc="upper right", fontsize=6, ncol=2)

    for col in range(ncols):
        axes[nrows - 1][col].set_xlabel("Day of year", fontsize=8)

    fig.suptitle(
        "FIXCIT d789025 Exp 14  |  per_step (solid) vs init_only (dashed/alt colors)",
        fontsize=11, fontweight="bold", y=0.995,
    )
    out = results_dir / "comparison_modes.png"
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Saved: {out}")

    # Print peak values for IEPOX/ISOPOOH
    print("\nPeak IEPOX/ISOPOOH values (ppbv):")
    for label, df in sims.items():
        iepox_peak = to_ppbv(df["IEPOX_sum"]).max() if "IEPOX_sum" in df.columns else 0
        isopooh_peak = to_ppbv(df["ISOPOOH_sum"]).max() if "ISOPOOH_sum" in df.columns else 0
        print(f"  {label:20s}: IEPOX={iepox_peak:6.2f}  ISOPOOH={isopooh_peak:6.2f}")

    if "iepox" in obs_data:
        obs_iepox = obs_data["iepox"]["value"].max()
        obs_isopooh = obs_data["isopooh"]["value"].max()
        print(f"  {'Observations':20s}: IEPOX={obs_iepox:6.2f}  ISOPOOH={obs_isopooh:6.2f}")


if __name__ == "__main__":
    main()
