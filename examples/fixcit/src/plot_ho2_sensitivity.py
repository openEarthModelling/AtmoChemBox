#!/usr/bin/env python3
"""
Plot sensitivity comparison for HO₂ budget experiments.

6 cases: base, k(RO2+HO2)×3, k(RO2+HO2)×5, k(HO2NO2)×3, k(HO2NO2)×5, combo
Compared against observations for 12 key species.
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SRC_DIR = Path(__file__).resolve().parent
RESULTS_ROOT = SRC_DIR / "results"
OBS_PATH = SRC_DIR.parent / "output" / "d789025_wide.csv"
FIGURE_DIR = SRC_DIR / "results" / "ho2_sensitivity"

M_air = 2.455e19

# Simulation cases: (dir_name, label, color, linestyle)
CASES = [
    ("sens_base", "Base", "#1f77b4", "-"),
    ("kho2_3x", "k(RO₂+HO₂)×3", "#ff7f0e", "--"),
    ("kho2_5x", "k(RO₂+HO₂)×5", "#d62728", "-."),
    ("ho2no2_3x", "k(HO₂NO₂_decomp)×3", "#2ca02c", "--"),
    ("ho2no2_5x", "k(HO₂NO₂_decomp)×5", "#9467bd", "-."),
    ("combo", "Combo (both×3)", "#8c564b", ":"),
]

# Species groups
ISOPOOH_SPECIES = ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
IEPOX_SPECIES = ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"]

# Panels: (column_or_group, display_name, unit)
PLOT_SPECIES = [
    ("isopooh", "ISOPOOH", "ppbv"),
    ("iepox", "IEPOX", "ppbv"),
    ("C5H8", "Isoprene", "ppbv"),
    ("HO2", "HO₂", "pptv"),
    ("OH", "OH", "pptv"),
    ("NO", "NO", "ppbv"),
    ("NO2", "NO₂", "ppbv"),
    ("O3", "O₃", "ppbv"),
    ("H2O2", "H₂O₂", "ppbv"),
    ("MVK", "MVK", "ppbv"),
    ("MACR", "MACR", "ppbv"),
    ("HCHO", "HCHO", "ppbv"),
]

# Observation keys
OBS_MAP = {
    "isopooh": "isopooh_ppbv", "iepox": "iepox_ppbv", "C5H8": "isoprene_ppbv",
    "HO2": "ho2_pptv", "OH": "oh_pptv", "NO": "no_ppbv", "NO2": "no2_ppbv",
    "O3": "o3_ppbv", "H2O2": "h2o2_ppbv", "MVK": "mvk_ppbv", "MACR": "macr_ppbv",
    "HCHO": "hcho_ppbv",
}


def load_obs():
    obs = pd.read_csv(OBS_PATH)
    return obs


def get_obs_series(obs, obs_key, doy_start, doy_end):
    mask = (obs['doy'] >= doy_start) & (obs['doy'] <= doy_end)
    subset = obs[mask].copy()
    t_hours = (subset['doy'].values - doy_start) * 24.0
    if obs_key in subset.columns:
        return t_hours, subset[obs_key].values
    return t_hours, np.full(len(subset), np.nan)


def compute_sum(df, species_list, unit="ppbv"):
    total = np.zeros(len(df))
    for sp in species_list:
        if sp in df.columns:
            if unit == "ppbv":
                total += df[sp].values / M_air * 1e9
            elif unit == "pptv":
                total += df[sp].values / M_air * 1e12
    return total


def get_sim_values(df, col_name, unit):
    if col_name == "isopooh":
        return compute_sum(df, ISOPOOH_SPECIES, unit)
    elif col_name == "iepox":
        return compute_sum(df, IEPOX_SPECIES, unit)
    elif col_name in df.columns:
        if unit == "ppbv":
            return df[col_name].values / M_air * 1e9
        elif unit == "pptv":
            return df[col_name].values / M_air * 1e12
    return None


def main():
    print("Loading observations...")
    obs = load_obs()
    doy_start = 28.7493
    doy_end = 29.1061

    # Load all simulation data
    sim_data = {}
    for case_name, label, _, _ in CASES:
        csv_path = RESULTS_ROOT / case_name / "selected_species_concentrations.csv"
        if not csv_path.exists():
            print(f"  WARNING: {csv_path} not found, skipping {case_name}")
            continue
        sim_data[case_name] = pd.read_csv(csv_path)
        print(f"  Loaded {case_name}: {len(sim_data[case_name])} rows")

    if not sim_data:
        print("No simulation data found!")
        sys.exit(1)

    # === Summary table ===
    print("\n" + "=" * 100)
    print("  PEAK VALUES SUMMARY")
    print("=" * 100)
    print(f"{'Species':14s} {'Obs':>10s}", end="")
    for _, label, _, _ in CASES:
        print(f" {label:>20s}", end="")
    print()
    print("-" * 140)

    for col_name, display_name, unit in PLOT_SPECIES:
        obs_key = OBS_MAP.get(col_name, "")
        _, y_obs = get_obs_series(obs, obs_key, doy_start, doy_end)
        obs_peak = np.nanmax(y_obs) if np.any(y_obs > 0) else 0
        print(f"{display_name:14s} {obs_peak:10.2f}", end="")

        for case_name, label, _, _ in CASES:
            if case_name not in sim_data:
                print(f" {'N/A':>20s}", end="")
                continue
            df = sim_data[case_name]
            y = get_sim_values(df, col_name, unit)
            if y is not None:
                print(f" {np.max(y):20.3f}", end="")
            else:
                print(f" {'---':>20s}", end="")
        print()

    # === Plot ===
    n_species = len(PLOT_SPECIES)
    n_cols = 4
    n_rows = (n_species + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(22, 4 * n_rows))
    axes = axes.flatten()

    for idx, (col_name, display_name, unit) in enumerate(PLOT_SPECIES):
        ax = axes[idx]

        # Plot observations
        obs_key = OBS_MAP.get(col_name, "")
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
            y = get_sim_values(df, col_name, unit)
            if y is not None:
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
               loc='upper center', ncol=7, fontsize=10,
               bbox_to_anchor=(0.5, 1.02))

    fig.suptitle('HO₂ Budget Sensitivity Study\n'
                 'FIXCIT Exp 14 — k(RO₂+HO₂) scaling & k(HO₂NO₂ decomp) scaling',
                 fontsize=14, fontweight='bold', y=1.06)

    plt.tight_layout()
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = FIGURE_DIR / "ho2_sensitivity_comparison.png"
    fig.savefig(out_path, dpi=150, bbox_inches='tight')
    print(f"\nSaved: {out_path}")

    # === Comparison table with base ratio ===
    print("\n" + "=" * 100)
    print("  RATIO TO BASE (1.0 = same as base)")
    print("=" * 100)

    # Get base peaks
    base_peaks = {}
    if "sens_base" in sim_data:
        for col_name, _, unit in PLOT_SPECIES:
            y = get_sim_values(sim_data["sens_base"], col_name, unit)
            base_peaks[col_name] = np.max(y) if y is not None else 1.0

    print(f"{'Species':14s}", end="")
    for _, label, _, _ in CASES:
        print(f" {label:>20s}", end="")
    print()

    for col_name, display_name, unit in PLOT_SPECIES:
        print(f"{display_name:14s}", end="")
        base_v = base_peaks.get(col_name, 1.0)
        for case_name, label, _, _ in CASES:
            if case_name not in sim_data:
                print(f" {'---':>20s}", end="")
                continue
            y = get_sim_values(sim_data[case_name], col_name, unit)
            if y is not None:
                ratio = np.max(y) / base_v if base_v > 0 else 0
                if case_name == "sens_base":
                    print(f" {np.max(y):20.3f}", end="")
                else:
                    print(f" {'×'+f'{ratio:.2f}':>20s}", end="")
            else:
                print(f" {'---':>20s}", end="")
        print()

    print("\n" + "=" * 100)


if __name__ == "__main__":
    main()
