#!/usr/bin/env python3
"""The numbers quoted in the paper, recomputed from the archived data (no simulation).

    python paper_v1.0/scripts/paper_numbers.py

Prints, for every number quoted in the text, the value in the manuscript next
to the value recomputed from paper_v1.0/data/ (after a rerun: pass
--data paper_v1.0/regenerated to use the rerun output instead).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parents[1]

# Table 2 (T = 270 K): NO + O3, NO2 + O, NO2 photolysis at SUN = 1
K8, K9, K10 = 6.062e-15, 1.069e-11, 1.289e-2
M_AIR = 2.461e19                                   # molec cm-3 used for ppbv in the paper
SUN_MIN_DAY = 0.1
GROUPS = {"MACR": ["MACR"], "MVK": ["MVK"], "HAC": ["ACETOL"],
          "IEPOX": ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"],
          "ISOPOOH": ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"]}


def _row(label, paper, recomputed, fmt="{:.2f}"):
    """One line: what is quoted in the paper next to what the data give."""
    quoted = "-" if paper is None else "%.2g" % paper
    print(f"  {label:52s} {quoted:>10s} {fmt.format(recomputed):>12s}")


def stratospheric(data: Path):
    print("Sect. 3.2  Chapman + NOx")
    ens = pd.read_csv(data / "stratospheric/chapman_ensemble/chapman_ensemble.csv")
    runs = [c for c in ens.columns if c.startswith("run_")]
    o3ss = float(ens["O3_ss"].iloc[0])
    rel = np.abs(ens[runs].iloc[-1].values - o3ss) / o3ss
    _row("steady state [O3] (molec cm-3)", 2.52e12, o3ss, "{:.3e}")
    _row("terminal error, max (%)", 0.55, 100 * rel.max())
    _row("terminal error, median (%)", 0.14, 100 * float(np.median(rel)))

    sp = pd.read_csv(data / "stratospheric/full_diurnal/all_species_concentrations.csv")
    ev = pd.read_csv(data / "stratospheric/full_diurnal/environment_variables.csv")
    sun = ev["sun"].values
    rel = np.abs(sp["NO"] / sp["NO2"] - (K9 * sp["O"] + K10 * sun) / (K8 * sp["O3"])) \
        / ((K9 * sp["O"] + K10 * sun) / (K8 * sp["O3"]))
    noon = sun >= 0.9
    dusk = (sun >= SUN_MIN_DAY) & (sun < 0.3)
    _row("NO/NO2 vs Leighton, near noon: mean (%)", 0.09, 100 * rel[noon].mean())
    _row("NO/NO2 vs Leighton, near noon: max (%)", 0.22, 100 * rel[noon].max())
    _row("NO/NO2 vs Leighton, dawn/dusk: mean (%)", 6.0, 100 * rel[dusk].mean())
    _row("NO/NO2 vs Leighton, dawn/dusk: max (%)", 15.5, 100 * rel[dusk].max())
    t = sp["time"].values / 3600.0
    first_night = sp["O3"].values[np.argmin(np.abs(t - 6.0))] / sp["O3"].values[0] - 1.0
    _row("O3 change during the first night (%)", -0.04, 100 * first_night)
    per_day = int(round(86400.0 / np.median(np.diff(sp["time"].values))))
    first, last = sp["O3"].values[:per_day].mean(), sp["O3"].values[-per_day:].mean()
    _row("O3 daily mean, day 20 vs day 1 (%)", 32.0, 100 * (last / first - 1.0))


def _peaks(csv: Path) -> dict:
    sim = pd.read_csv(csv)
    return {name: float(sim[species].sum(axis=1).max() / M_AIR * 1e9) for name, species in GROUPS.items()}


def fixcit(data: Path):
    print("Sect. 3.3  FIXCIT chamber experiment (kdil = 1.2e-5 s-1, 10 s steps)")
    table = pd.read_csv(data / "fixcit/output/peak_ratios.csv").set_index("species")
    quoted = {"isoprene": 1.00, "O3": 0.997, "NO": 0.987, "NO2": 0.998, "MACR": 1.38,
              "MVK": 1.38, "HAC": 1.88, "IEPOX": 0.56, "ISOPOOH": 0.50}
    peaks = {"O3": (711.1, 5.98), "NO": (280.5, 6.66), "NO2": (527.8, 7.36)}
    for name, paper_value in quoted.items():
        _row(f"sim/obs peak ratio, {name}", paper_value, table.loc[name, "sim_obs"], "{:.3f}")
    for name, (ppbv, hour) in peaks.items():
        _row(f"simulated peak of {name} (ppbv)", ppbv, table.loc[name, "sim_peak_ppbv"], "{:.1f}")
        _row(f"time of the {name} peak (h)", hour, table.loc[name, "t_sim_peak_h"])

    base = _peaks(data / "fixcit/sensitivity/kdil0/selected_species_concentrations.csv")
    nodil = pd.read_csv(data / "fixcit/sensitivity/kdil0/peak_ratios.csv").set_index("species")["sim_obs"]
    print("  sensitivity: no dilution")
    for name in ("HAC", "IEPOX", "MACR", "MVK"):
        _row(f"sim/obs peak ratio, {name}", {"HAC": 2.32, "IEPOX": 0.63, "MACR": 1.44, "MVK": 1.44}[name],
             nodil[name], "{:.3f}")
    dt60 = _peaks(data / "fixcit/sensitivity/kdil0_dt60/selected_species_concentrations.csv")
    print("  sensitivity: no dilution, 60 s steps instead of 10 s (peak change in %)")
    for name, paper_value in (("MACR", 45), ("MVK", 45), ("HAC", 45), ("IEPOX", -45), ("ISOPOOH", -45)):
        _row(name, paper_value, 100 * (dt60[name] / base[name] - 1.0), "{:+.1f}")


def flux(figures: Path):
    print("Sect. 3.3.4  Reaction-flux network (0-6 h mean, ppbv h-1)")
    edges = pd.read_csv(figures / "fig_6_flux_graph_data.csv").set_index(["from", "to"])["ppbv_h"]
    for src, dst, paper_value in (("TISOPA", "ISOPBO2", 86), ("ISOPBO2", "TISOPA", 79),
                                  ("CISOPA", "ISOPBO2", 19), ("C5H8", "TISOPA", 8.2), ("C5H8", "CISOPC", 6.8),
                                  ("ISOPBOOH", "IEPOXB", 2.5), ("ISOPDOOH", "IEPOXB", 1.3)):
        _row(f"{src} -> {dst}", paper_value, edges[(src, dst)], "{:.2f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=PAPER / "data")
    parser.add_argument("--figures", type=Path, default=PAPER / "figures/source_data",
                        help="Directory holding fig_6_flux_graph_data.csv")
    args = parser.parse_args()
    print(f"{'':54s} {'paper':>10s} {'recomputed':>12s}")
    if (args.data / "stratospheric").is_dir():
        stratospheric(args.data)
    else:
        print("Sect. 3.2  stratospheric output not found")
    print()
    if (args.data / "fixcit/output/peak_ratios.csv").is_file():
        fixcit(args.data)
    else:
        print("Sect. 3.3  FIXCIT peak table not found")
    print()
    if (args.figures / "fig_6_flux_graph_data.csv").is_file():
        flux(args.figures)


if __name__ == "__main__":
    main()
