#!/usr/bin/env python3
"""Plot FIXCIT d789025 simulation results vs observations."""

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from data_extractor import extract_figure4_data
from mat_loader import get_experiment_bounds


def load_simulation(sim_csv: Path) -> pd.DataFrame:
    """Load simulation output and convert time to DOY."""
    bounds = get_experiment_bounds()
    doy_start = bounds[7][0]  # Exp 8 start DOY
    df = pd.read_csv(sim_csv)
    df["doy"] = doy_start + df["time"] / 86400.0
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

    # Filter obs data to simulation time window
    doy_start = df_sim["doy"].min()
    doy_end = df_sim["doy"].max()
    obs_filtered = {}
    for k, df in obs_data.items():
        mask = (df["doy"] >= doy_start - 0.01) & (df["doy"] <= doy_end + 0.01)
        obs_filtered[k] = df[mask].copy()

    # Summed species
    df_sim["IEPOX_sum"] = df_sim[["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]].sum(axis=1)
    isopooh_cols = [c for c in ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"] if c in df_sim.columns]
    df_sim["ISOPOOH_sum"] = df_sim[isopooh_cols].sum(axis=1)

    fig = plt.figure(figsize=(14, 18))
    gs = GridSpec(6, 2, figure=fig, hspace=0.35, wspace=0.25)

    panels = {
        "a": ("j_h2o2", None, "J$_{H2O2}$ (10$^{-4}$ s$^{-1}$)", "jvalue"),
        "b": ("isoprene", "C5H8", "Isoprene (ppbv)", "constrained"),
        "c": ("hcho", "HCHO", "HCHO (ppbv)", "constrained"),
        "d": ("iepox", "IEPOX_sum", "IEPOX (ppbv)", "free"),
        "e": ("macr", "MACR", "MACR (ppbv)", "constrained"),
        "f": ("oh", "OH", "OH (10$^6$ cm$^{-3}$)", "constrained"),
        "g": ("no", "NO", "NO (ppbv)", "constrained"),
        "h": ("o3", "O3", "O$_3$ (ppbv)", "constrained"),
        "i": ("isopooh", "ISOPOOH_sum", "ISOPOOH (ppbv)", "free"),
        "j": ("hac", "ACETOL", "HAC (ppbv)", "constrained"),
        "k": ("mvk", "MVK", "MVK (ppbv)", "constrained"),
        "l": ("ho2", "HO2", "HO$_2$ (pptv)", "constrained"),
    }

    xlim = (22.0, 22.25)

    for i, (label, (obs_key, sim_col, ylabel, status)) in enumerate(panels.items()):
        row = i // 2
        col = i % 2
        ax = fig.add_subplot(gs[row, col])

        obs_ymin, obs_ymax = np.inf, -np.inf
        sim_ymin, sim_ymax = np.inf, -np.inf

        # Plot observation
        if obs_key and obs_key in obs_filtered:
            df_obs = obs_filtered[obs_key]
            vals = df_obs["value"].dropna()
            if len(vals) > 0:
                obs_ymin = vals.min()
                obs_ymax = vals.max()
            ax.scatter(df_obs["doy"], df_obs["value"], c="gray", s=3, alpha=0.5, label="Obs")

        # Plot simulation
        if sim_col and sim_col in df_sim.columns:
            unit = _get_unit(obs_key)
            sim_values = convert_sim_units(df_sim, sim_col, unit, M_air)
            valid = sim_values.dropna()
            if len(valid) > 0:
                sim_ymin = valid.min()
                sim_ymax = valid.max()
            ax.plot(df_sim["doy"], sim_values, "r-", lw=1.5, label="Sim")

        # Set ylim from data range with tight padding
        all_vals = []
        if obs_ymin < np.inf:
            all_vals.append(df_obs["value"].dropna())
        if sim_ymin < np.inf:
            all_vals.append(sim_values.dropna())
        if all_vals:
            combined = pd.concat(all_vals)
            lo = combined.quantile(0.01)
            hi = combined.quantile(0.99)
            span = hi - lo if hi > lo else abs(hi) * 0.1 if abs(hi) > 0 else 1.0
            ax.set_ylim(lo - 0.05 * span, hi + 0.08 * span)

        ax.set_ylabel(ylabel, fontsize=9)
        ax.set_xlim(xlim)
        status_label = {"constrained": " [constrained]", "free": " [free]", "jvalue": ""}.get(status, "")
        ax.set_title(f"({label}){status_label}", loc="left", fontweight="bold", fontsize=10)
        ax.tick_params(labelsize=8)
        ax.grid(True, linestyle="--", alpha=0.4)

        if i == 0:
            ax.legend(loc="upper right", fontsize=8)

        if row == 5:
            ax.set_xlabel("Day of year", fontsize=9)

    fig.suptitle(
        "FIXCIT d789025 — Simulation (red) vs Observations (gray)\n[free] = model prediction, [constrained] = forced to obs",
        fontsize=13,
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
    sim_csv = Path(__file__).resolve().parent.parent / "results" / "sim_output" / "selected_species_concentrations.csv"
    output_dir = Path(__file__).parent.parent / "results"
    output_dir.mkdir(parents=True, exist_ok=True)

    print("Loading observational data...")
    obs_data = extract_figure4_data()

    print("Loading simulation data...")
    df_sim = load_simulation(sim_csv)

    print("Generating comparison plot...")
    plot_comparison(obs_data, df_sim, output_path=str(output_dir / "sim_vs_obs.png"))


if __name__ == "__main__":
    main()
