#!/usr/bin/env python3
"""Plot FIXCIT d789025 simulation results vs observations."""

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from data_extractor import extract_figure4_data


def load_simulation(sim_csv: Path) -> pd.DataFrame:
    """Load simulation output and convert time to DOY."""
    df = pd.read_csv(sim_csv)
    # Simulation starts at t=0 corresponding to DOY=22.0
    df["doy"] = 22.0 + df["time"] / 86400.0
    return df


def convert_sim_units(df_sim: pd.DataFrame, species: str, unit: str, M_air: float) -> pd.Series:
    """Convert simulation concentration (molec/cm3) to observation units."""
    if species not in df_sim.columns:
        return pd.Series(np.nan, index=df_sim.index)
    conc = df_sim[species]
    if unit == "ppbv":
        return conc / M_air * 1e9
    elif unit == "pptv":
        return conc / M_air * 1e12
    elif unit == "1e6_cm-3":
        return conc / 1e6
    else:
        return conc


def plot_comparison(obs_data: dict, df_sim: pd.DataFrame, output_path: str = "sim_vs_obs.pdf"):
    """Generate 12-panel comparison plot."""
    M_air = 2.461e19  # molec/cm3 from initial state

    # Summed species
    df_sim["IEPOX_sum"] = df_sim[["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]].sum(axis=1)
    df_sim["ISOPOOH_sum"] = df_sim["NISOPOOH"]

    fig = plt.figure(figsize=(14, 18))
    gs = GridSpec(6, 2, figure=fig, hspace=0.35, wspace=0.25)

    panels = {
        "a": ("J_H2O2", None, "J$_{H2O2}$ (10$^{-4}$ s$^{-1}$)"),
        "b": ("isoprene", "C5H8", "Isoprene (ppbv)"),
        "c": ("hcho", "HCHO", "HCHO (ppbv)"),
        "d": ("iepox", "IEPOX_sum", "IEPOX (ppbv)"),
        "e": ("macr", "MACR", "MACR (ppbv)"),
        "f": ("oh", "OH", "OH (10$^6$ cm$^{-3}$)"),
        "g": ("no", "NO", "NO (ppbv)"),
        "h": ("o3", "O3", "O$_3$ (ppbv)"),
        "i": ("isopooh", "ISOPOOH_sum", "ISOPOOH (ppbv)"),
        "j": ("hac", "ACETOL", "HAC (ppbv)"),
        "k": ("mvk", "MVK", "MVK (ppbv)"),
        "l": ("ho2", "HO2", "HO$_2$ (pptv)"),
    }

    xlim = (22.0, 22.25)

    for i, (label, (obs_key, sim_col, ylabel)) in enumerate(panels.items()):
        row = i // 2
        col = i % 2
        ax = fig.add_subplot(gs[row, col])

        # Plot observation
        if obs_key and obs_key in obs_data:
            df_obs = obs_data[obs_key]
            value_col = [c for c in df_obs.columns if c != "doy"][0]
            ax.scatter(df_obs["doy"], df_obs[value_col], c="gray", s=3, alpha=0.5, label="Obs")

        # Plot simulation
        if sim_col and sim_col in df_sim.columns:
            unit = _get_unit(obs_key)
            sim_values = convert_sim_units(df_sim, sim_col, unit, M_air)
            ax.plot(df_sim["doy"], sim_values, "r-", lw=1.5, label="Sim")

        ax.set_ylabel(ylabel, fontsize=9)
        ax.set_xlim(xlim)
        ax.set_title(f"({label})", loc="left", fontweight="bold", fontsize=10)
        ax.tick_params(labelsize=8)
        ax.grid(True, linestyle="--", alpha=0.4)

        if i == 0:
            ax.legend(loc="upper right", fontsize=8)

        if row == 5:
            ax.set_xlabel("Day of year", fontsize=9)

    fig.suptitle(
        "FIXCIT d789025 — Simulation (red) vs Observations (gray)",
        fontsize=14,
        y=0.995,
    )

    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    print(f"Saved: {output_path}")


def _get_unit(obs_key: str) -> str:
    """Return unit for observation key."""
    units = {
        "isoprene": "ppbv",
        "hcho": "ppbv",
        "oh": "1e6_cm-3",
        "ho2": "pptv",
        "o3": "ppbv",
        "no": "ppbv",
        "iepox": "ppbv",
        "isopooh": "ppbv",
        "macr": "ppbv",
        "mvk": "ppbv",
        "hac": "ppbv",
    }
    return units.get(obs_key, "ppbv")


def main():
    data_dir = Path(__file__).parent.parent / "data" / "d789025" / "Datasets"
    sim_csv = Path(__file__).parent.parent / "results" / "sim_output" / "selected_species_concentrations.csv"

    print("Loading observational data...")
    obs_data = extract_figure4_data(data_dir)

    print("Loading simulation data...")
    df_sim = load_simulation(sim_csv)

    print("Generating comparison plot...")
    plot_comparison(obs_data, df_sim, output_path="results/sim_vs_obs.pdf")


if __name__ == "__main__":
    main()
