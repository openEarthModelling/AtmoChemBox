#!/usr/bin/env python3
"""Simulated/observed peak mixing-ratio ratios of a FIXCIT run (Sect. 3.3.3).

Reads ``selected_species_concentrations.csv`` from a simulation directory and
the observation wide CSV, converts the simulated concentrations (molec/cm3) to
ppbv with a fixed air number density, sums the isomer groups the instruments
report together (IEPOX, ISOPOOH), and prints for every species the simulated
peak next to the observed peak over the experiment window, with the time each
peak occurs at.

Usage (from examples/fixcit/src):
    python peak_ratios.py ../output/<run name> [--out peaks.csv]
"""
import argparse
from pathlib import Path

import pandas as pd

from data_extractor import load_from_wide_csv, get_experiment_bounds_from_csv

M_AIR = 2.461e19     # molec/cm3 (~1013 hPa, 298 K): ppbv = molec/cm3 / M_AIR * 1e9

# name -> (mechanism species summed for the comparison, observation key)
SPECIES = {
    "isoprene": (["C5H8"], "isoprene"),
    "O3": (["O3"], "o3"),
    "NO": (["NO"], "no"),
    "NO2": (["NO2"], "no2"),
    "MACR": (["MACR"], "macr"),
    "MVK": (["MVK"], "mvk"),
    "HAC": (["ACETOL"], "hac"),                          # hydroxyacetone
    "IEPOX": (["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"], "iepox"),
    "ISOPOOH": (["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"], "isopooh"),
}


def peak_ratios(sim_dir, experiment=14, m_air=M_AIR) -> pd.DataFrame:
    """Peak table of one run: sim peak, obs peak (ppbv), their times (h) and ratio."""
    sim = pd.read_csv(Path(sim_dir) / "selected_species_concentrations.csv")
    obs = load_from_wide_csv()
    t0, t1 = get_experiment_bounds_from_csv()[experiment - 1]

    rows = []
    for key, (species, obs_key) in SPECIES.items():
        series = sim[species].sum(axis=1) / m_air * 1e9
        o = obs[obs_key]
        o = o[(o["doy"] >= t0) & (o["doy"] <= t1)]
        sim_peak = float(series.max())
        obs_peak = float(o["value"].max())
        rows.append({
            "species": key,
            "sim_peak_ppbv": sim_peak,
            "t_sim_peak_h": float(sim["time"].iloc[int(series.values.argmax())] / 3600.0),
            "obs_peak_ppbv": obs_peak,
            "t_obs_peak_h": float((o["doy"].iloc[int(o["value"].values.argmax())] - t0) * 24.0),
            "sim_obs": sim_peak / obs_peak if obs_peak > 0 else float("nan"),
        })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description="Sim/obs peak ratios of a FIXCIT run")
    parser.add_argument("sim_dir", help="Simulation output directory")
    parser.add_argument("--experiment", type=int, default=14,
                        help="Experiment index (default: 14, 28 January)")
    parser.add_argument("--out", default=None, help="Write the table to this CSV")
    args = parser.parse_args()

    table = peak_ratios(args.sim_dir, experiment=args.experiment)
    with pd.option_context("display.width", 120, "display.max_columns", 20):
        print(table.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    if args.out:
        table.to_csv(args.out, index=False)
        print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
