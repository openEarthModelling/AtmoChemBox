#!/usr/bin/env python3
"""
Plot sensitivity comparison: 4 simulations (base, sens50, sens20, sens0) vs observations.

Generates multi-panel figure comparing key species across all sensitivity cases.
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib

matplotlib.use('Agg')

SRC_DIR = Path(__file__).resolve().parent
RESULTS_ROOT = SRC_DIR / "results"
OBS_PATH = SRC_DIR.parent / "output" / "d789025_wide.csv"
FIGURE_DIR = SRC_DIR / "results" / "sensitivity_comparison"

M_air = 2.455e19  # molec/cm³ at 298K, 1atm

# Simulation cases
CASES = [
    ("sens_base", "Base (100%)", "#1f77b4", "-"),
    ("sens50", "50%", "#ff7f0e", "--"),
    ("sens20", "20%", "#2ca02c", "-."),
    ("sens0", "0% (off)", "#d62728", ":"),
]

# ISOPOOH and IEPOX component species
ISOPOOH_SPECIES = ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
IEPOX_SPECIES = ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]

# Species to plot: (column_name, display_name, unit, obs_key)
PLOT_SPECIES = [
    ("isopooh", "ISOPOOH", "ppbv", "isopooh_ppbv"),
    ("iepox", "IEPOX", "ppbv", "iepox_ppbv"),
    ("C5H8", "Isoprene", "ppbv", "isoprene_ppbv"),
    ("HO2", "HO₂", "pptv", "ho2_pptv"),
    ("OH", "OH", "pptv", "oh_pptv"),
    ("NO", "NO", "ppbv", "no_ppbv"),
    ("NO2", "NO₂", "ppbv", "no2_ppbv"),
    ("O3", "O₃", "ppbv", "o3_ppbv"),
    ("H2O2", "H₂O₂", "ppbv", "h2o2_ppbv"),
    ("MVK", "MVK", "ppbv", "mvk_ppbv"),
    ("MACR", "MACR", "ppbv", "macr_ppbv"),
    ("HCHO", "HCHO", "ppbv", "hcho_ppbv"),
]


def load_obs():
    """Load observational data."""
    obs = pd.read_csv(OBS_PATH)
    return obs


def get_obs_series(obs, obs_key, doy_start, doy_end):
    """Extract observation time series for a given key."""
    mask = (obs['doy'] >= doy_start) & (obs['doy'] <= doy_end)
    subset = obs[mask].copy()
    t_hours = (subset['doy'].values - doy_start) * 24.0
    if obs_key in subset.columns:
        return t_hours, subset[obs_key].values
    return t_hours, np.full(len(subset), np.nan)


def compute_sum(df, species_list, unit="ppbv"):
    """Sum multiple species columns, converting to desired unit."""
    total = np.zeros(len(df))
    for sp in species_list:
        if sp in df.columns:
            if unit == "ppbv":
                total += df[sp].values / M_air * 1e9
            elif unit == "pptv":
                total += df[sp].values / M_air * 1e12
    return total


def main():
    print("Loading observations...")
    obs = load_obs()

    # Experiment bounds
    doy_start = 28.7493
    doy_end = 29.1061

    # Load all simulation data
    sim_data = {}
    for case_name, label, _, _ in CASES:
        case_dir = RESULTS_ROOT / case_name
        csv_path = case_dir / "selected_species_concentrations.csv"
        if not csv_path.exists():
            print(f"  WARNING: {csv_path} not found, skipping {case_name}")
            continue
        sim_data[case_name] = pd.read_csv(csv_path)
        print(f"  Loaded {case_name}: {len(sim_data[case_name])} rows, "
              f"t_max={sim_data[case_name]['time'].max()/3600:.2f}h")

    if not sim_data:
        print("No simulation data found!")
        sys.exit(1)

    # Create figure
    n_species = len(PLOT_SPECIES)
    n_cols = 4
    n_rows = (n_species + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(20, 4 * n_rows))
    axes = axes.flatten()

    for idx, (col_name, display_name, unit, obs_key) in enumerate(PLOT_SPECIES):
        ax = axes[idx]

        # Plot observations
        t_obs, y_obs = get_obs_series(obs, obs_key, doy_start, doy_end)
        valid = y_obs > 0
        if np.any(valid):
            ax.scatter(t_obs[valid], y_obs[valid], c='black', s=8, alpha=0.6,
                       zorder=5, label='Obs' if idx == 0 else "")

        # Plot simulations
        for case_name, label, color, ls in CASES:
            if case_name not in sim_data:
                continue
            df = sim_data[case_name]
            t_hours = df['time'].values / 3600.0

            if col_name == "isopooh":
                y = compute_sum(df, ISOPOOH_SPECIES, unit)
            elif col_name == "iepox":
                y = compute_sum(df, IEPOX_SPECIES, unit)
            elif col_name in df.columns:
                if unit == "ppbv":
                    y = df[col_name].values / M_air * 1e9
                elif unit == "pptv":
                    y = df[col_name].values / M_air * 1e12
                else:
                    y = df[col_name].values
            else:
                continue

            ax.plot(t_hours, y, color=color, linestyle=ls, linewidth=1.5,
                    label=label if idx == 0 else "")

        ax.set_title(display_name, fontsize=12, fontweight='bold')
        ax.set_xlabel('Time (h)')
        ax.set_ylabel(unit)
        ax.set_xlim(0, (doy_end - doy_start) * 24)
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(-2, 3))
        ax.grid(True, alpha=0.3)

    # Hide unused axes
    for idx in range(n_species, len(axes)):
        axes[idx].set_visible(False)

    # Legend
    fig.legend(['Observations'] + [label for _, label, _, _ in CASES],
               loc='upper center', ncol=5, fontsize=11,
               bbox_to_anchor=(0.5, 1.02))

    fig.suptitle('RO₂ Unimolecular Isomerization Rate Sensitivity Study\n'
                 'FIXCIT Experiment 14 — MCM v3.3.1 Isoprene + CH₃ONO',
                 fontsize=14, fontweight='bold', y=1.06)

    plt.tight_layout()

    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIGURE_DIR / "sensitivity_comparison.png"
    fig.savefig(out_path, dpi=150, bbox_inches='tight')
    print(f"\nSaved: {out_path}")

    # Also print summary table
    print("\n" + "=" * 80)
    print("  SUMMARY: Peak values by case")
    print("=" * 80)
    print(f"{'Species':12s} {'Obs':>10s}", end="")
    for _, label, _, _ in CASES:
        print(f" {label:>12s}", end="")
    print()
    print("-" * 70)

    for col_name, display_name, unit, obs_key in PLOT_SPECIES:
        # Observation peak
        _, y_obs = get_obs_series(obs, obs_key, doy_start, doy_end)
        obs_peak = np.nanmax(y_obs) if np.any(y_obs > 0) else 0
        print(f"{display_name:12s} {obs_peak:10.3f}", end="")

        for case_name, label, _, _ in CASES:
            if case_name not in sim_data:
                print(f" {'N/A':>12s}", end="")
                continue
            df = sim_data[case_name]
            if col_name == "isopooh":
                y = compute_sum(df, ISOPOOH_SPECIES, unit)
            elif col_name == "iepox":
                y = compute_sum(df, IEPOX_SPECIES, unit)
            elif col_name in df.columns:
                if unit == "ppbv":
                    y = df[col_name].values / M_air * 1e9
                elif unit == "pptv":
                    y = df[col_name].values / M_air * 1e12
                else:
                    y = df[col_name].values
            else:
                y = np.array([0])
            print(f" {np.max(y):12.3f}", end="")
        print()

    print("\n" + "=" * 80)


if __name__ == "__main__":
    main()
