#!/usr/bin/env python3
"""Plot FIXCIT d789025 simulation results vs observations.

Produces two figures:
1. Photolysis rates (J-values) time series
2. Species comparison (observations vs simulation)
"""

import sys
from pathlib import Path

RUNNER_DIR = Path(__file__).resolve().parents[3]  # = cantera_runner (cantera_sim/custom_rates)
sys.path.insert(0, str(RUNNER_DIR))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv
from mat_loader import FIELD_MAP

M_AIR = 2.461e19  # molec/cm3

# J-value keys from FIELD_MAP
JVALUE_KEYS = [k for k, (_, u) in FIELD_MAP.items() if k.startswith("j_") and u == "s-1"]

JVALUE_LABELS = {
    "j_o3_o1d": "J(O3->O1D)", "j_o3_o3p": "J(O3->O3P)",
    "j_h2o2": "J(H2O2)", "j_no2": "J(NO2)",
    "j_no3_no": "J(NO3->NO)", "j_no3_no2": "J(NO3->NO2)",
    "j_hono": "J(HONO)", "j_hno3": "J(HNO3)",
    "j_hcho_h": "J(HCHO->H)", "j_hcho_h2": "J(HCHO->H2)",
    "j_ch3cho": "J(CH3CHO)", "j_ch3coch3": "J(CH3COCH3)",
    "j_c3h7cho_hco": "J(C3H7CHO)", "j_iprcho": "J(IPRCHO)",
    "j_macr_h": "J(MACR->H)", "j_macr_hco": "J(MACR->HCO)",
    "j_c5hpald1": "J(C5HPALD1)", "j_mek": "J(MEK)",
    "j_mvk_c2h3": "J(MVK->C2H3)", "j_mvk_co": "J(MVK->CO)",
    "j_glyox_h2": "J(GLYOX->H2)", "j_glyox_hcho": "J(GLYOX->HCHO)",
    "j_glyox_hco": "J(GLYOX->HCO)", "j_mglyox": "J(MGLYOX)",
    "j_bi acet": "J(BIACET)", "j_ch3ooh": "J(CH3OOH)",
    "j_ch3no3": "J(CH3NO3)", "j_ic3h7no3": "J(iC3H7NO3)",
    "j_nc3h7no3": "J(nC3H7NO3)", "j_tc4h9no3": "J(tC4H9NO3)",
    "j_noa": "J(NOA)", "j_ch3ono": "J(CH3ONO)",
}

# Species panels: (obs_key, sim_col, ylabel)
# Ordered: reactant → first-gen products → low-NOx products → radicals →
#          NOx/Ox → other products → injected OH source
SPECIES_PANELS = [
    # Reactant
    ("isoprene", "C5H8",          "Isoprene (ppbv)"),
    # First-generation products
    ("hcho",     "HCHO",          "HCHO (ppbv)"),
    ("macr",     "MACR",          "MACR (ppbv)"),
    ("mvk",      "MVK",           "MVK (ppbv)"),
    ("hac",      "ACETOL",        "HAC (ppbv)"),
    # Low-NOx key products
    ("iepox",    "IEPOX_sum",     "IEPOX (ppbv)"),
    ("isopooh",  "ISOPOOH_sum",   "ISOPOOH (ppbv)"),
    # Radicals
    ("oh",       "OH",            "OH (pptv)"),
    ("ho2",      "HO2",           "HO$_2$ (pptv)"),
    # NOx / Ox
    ("no",       "NO",            "NO (ppbv)"),
    ("no2",      "NO2",           "NO$_2$ (ppbv)"),
    ("o3",       "O3",            "O$_3$ (ppbv)"),
    # Other oxidation products
    ("h2o2",     "H2O2",          "H$_2$O$_2$ (pptv)"),
    ("co",       "CO",            "CO (ppbv)"),
    ("hno3",     "HNO3",          "HNO$_3$ (ppbv)"),
    ("pna",      "HO2NO2",        "HO$_2$NO$_2$ (ppbv)"),
    ("ch3ooh",   "CH3OOH",        "CH$_3$OOH (ppbv)"),
    ("acetic",   "CH3CO2H",       "CH$_3$COOH (ppbv)"),
    ("hcooh",    "HCOOH",         "HCOOH (ppbv)"),
    ("mglyox",   "MGLYOX",        "MGLYOX (ppbv)"),
    # Injected OH source
    ("ch3ono",   "CH3ONO",        "CH$_3$ONO (ppbv)"),
]

SPECIES_UNITS = {"oh": "pptv", "ho2": "pptv", "h2o2": "pptv"}

# In hybrid mode (default): NO/NO2/O3 + CH3ONO are per-step constrained.
# In init_only mode: only CH3ONO is per-step constrained.
# In per_step mode: all OBSERVED + INJECTED species are constrained.
CONSTRAINED_SET = {"no", "no2", "o3", "h2o2", "ch3ono"}


def _get_unit(obs_key):
    return SPECIES_UNITS.get(obs_key, "ppbv")


def _convert_sim(conc, unit):
    if unit == "pptv":
        return conc / M_AIR * 1e12
    return conc / M_AIR * 1e9


def load_simulation(sim_csv, experiment_idx=14):
    bounds = get_experiment_bounds_from_csv()
    doy_start, doy_end = bounds[experiment_idx - 1]
    df = pd.read_csv(sim_csv)
    df["doy"] = doy_start + df["time"] / 86400.0
    return df, doy_start, doy_end


def plot_jvalues(obs_data, doy_start, doy_end, output_path):
    """Plot all J-values with non-zero data during the experiment."""
    active = []
    for key in JVALUE_KEYS:
        if key not in obs_data:
            continue
        df = obs_data[key]
        mask = (df["doy"] >= doy_start) & (df["doy"] <= doy_end)
        if df.loc[mask, "value"].max() > 1e-8:
            active.append(key)

    n = len(active)
    ncols = 4
    nrows = (n + ncols - 1) // ncols

    fig, axes = plt.subplots(nrows, ncols, figsize=(14, 2.2 * nrows),
                              sharex=True, squeeze=False)

    for i, key in enumerate(active):
        ax = axes[i // ncols][i % ncols]
        df = obs_data[key]
        mask = (df["doy"] >= doy_start - 0.01) & (df["doy"] <= doy_end + 0.01)
        vals = df.loc[mask]
        ax.plot(vals["doy"], vals["value"] * 1e4, "k-", lw=0.8, alpha=0.8)
        label = JVALUE_LABELS.get(key, key)
        ax.set_ylabel(f"{label}\n(10$^{{-4}}$ s$^{{-1}}$)", fontsize=7)
        ax.set_xlim(doy_start, doy_end)
        ax.tick_params(labelsize=7)
        ax.grid(True, linestyle="--", alpha=0.3)

    for i in range(n, nrows * ncols):
        axes[i // ncols][i % ncols].set_visible(False)

    for col in range(ncols):
        axes[nrows - 1][col].set_xlabel("Day of year", fontsize=8)

    fig.suptitle(
        f"FIXCIT d789025 Exp 14  |  Photolysis Rates  |  DOY {doy_start:.2f} - {doy_end:.2f}",
        fontsize=12, fontweight="bold", y=0.995,
    )
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Saved: {output_path} ({n} active J-values)")


def plot_species(obs_data, df_sim, doy_start, doy_end, output_path):
    """Plot all species: obs (gray) vs sim (red)."""
    # Summed species
    iepox_cols = [c for c in ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"] if c in df_sim.columns]
    df_sim["IEPOX_sum"] = df_sim[iepox_cols].sum(axis=1)
    isopooh_cols = [c for c in ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]
                    if c in df_sim.columns]
    df_sim["ISOPOOH_sum"] = df_sim[isopooh_cols].sum(axis=1)

    n = len(SPECIES_PANELS)
    ncols = 2
    nrows = (n + 1) // ncols

    fig, axes = plt.subplots(nrows, ncols, figsize=(12, 2.3 * nrows),
                              sharex=True, squeeze=False)

    for i, (obs_key, sim_col, ylabel) in enumerate(SPECIES_PANELS):
        ax = axes[i // ncols][i % ncols]
        unit = _get_unit(obs_key)
        letter = "abcdefghijklmnopqrstuvwxyz"[i]
        obs_mean = np.nan
        sim_mean = np.nan

        # Observation
        if obs_key in obs_data:
            df_o = obs_data[obs_key]
            mask = (df_o["doy"] >= doy_start - 0.01) & (df_o["doy"] <= doy_end + 0.01)
            vals = df_o.loc[mask]
            ax.scatter(vals["doy"], vals["value"], c="gray", s=4, alpha=0.5, label="Obs")
            obs_mean = vals["value"].mean()

        # Simulation
        if sim_col in df_sim.columns:
            sim_values = _convert_sim(df_sim[sim_col], unit)
            ax.plot(df_sim["doy"], sim_values, "r-", lw=1.5, label="Sim")
            sim_mean = sim_values.mean()

        # Y-limits from data
        all_vals = []
        if obs_key in obs_data:
            mask = (obs_data[obs_key]["doy"] >= doy_start - 0.01) & (obs_data[obs_key]["doy"] <= doy_end + 0.01)
            all_vals.append(obs_data[obs_key].loc[mask, "value"].dropna())
        if sim_col in df_sim.columns:
            all_vals.append(_convert_sim(df_sim[sim_col], unit).dropna())
        if all_vals:
            combined = pd.concat(all_vals)
            lo = combined.quantile(0.01)
            hi = combined.quantile(0.99)
            span = hi - lo if hi > lo else abs(hi) * 0.1 or 1.0
            ax.set_ylim(lo - 0.05 * span, hi + 0.08 * span)

        # Title with ratio
        ratio = sim_mean / obs_mean if obs_mean and obs_mean > 0 and not np.isnan(sim_mean) else np.nan
        status = "[constrained]" if obs_key in CONSTRAINED_SET else "[free]"
        ratio_str = f"  sim/obs={ratio:.2f}" if not np.isnan(ratio) else ""
        ax.set_title(f"({letter}) {status}{ratio_str}", loc="left", fontsize=9)
        ax.set_ylabel(ylabel, fontsize=8)
        ax.set_xlim(doy_start, doy_end)
        ax.tick_params(labelsize=7)
        ax.grid(True, linestyle="--", alpha=0.3)

        if i == 0:
            ax.legend(loc="upper right", fontsize=7)

    for col in range(ncols):
        axes[nrows - 1][col].set_xlabel("Day of year", fontsize=8)

    fig.suptitle(
        "FIXCIT d789025 Exp 14  |  Observations (gray) vs Simulation (red)",
        fontsize=12, fontweight="bold", y=0.995,
    )
    plt.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Saved: {output_path} ({n} species)")


def main():
    import argparse
    parser = argparse.ArgumentParser(description="Plot FIXCIT simulation results")
    parser.add_argument(
        "sim_dir",
        help="Path to a simulation output directory (e.g. ../output/sim_ch3ono_hybrid_nodil)",
    )
    parser.add_argument(
        "--exp", type=int, default=14,
        help="Experiment index (default: 14)",
    )
    args = parser.parse_args()

    sim_dir = Path(args.sim_dir).resolve()
    if not sim_dir.is_dir():
        raise FileNotFoundError(f"Simulation directory not found: {sim_dir}")

    sim_csv = sim_dir / "selected_species_concentrations.csv"
    if not sim_csv.exists():
        raise FileNotFoundError(f"Simulation CSV not found: {sim_csv}")

    print("Loading observational data...")
    obs_data = load_from_wide_csv()

    print(f"Loading simulation data: {sim_csv.name}")
    df_sim, doy_start, doy_end = load_simulation(sim_csv, experiment_idx=args.exp)

    # Output PNGs to the simulation directory
    print("Plotting J-values...")
    plot_jvalues(obs_data, doy_start, doy_end, str(sim_dir / "jvalues.png"))

    print("Plotting species comparison...")
    plot_species(obs_data, df_sim, doy_start, doy_end, str(sim_dir / "species_comparison.png"))


if __name__ == "__main__":
    main()
