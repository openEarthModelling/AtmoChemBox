#!/usr/bin/env python3
"""The numbers quoted in the paper, recomputed from the archived data (no simulation).

    PYTHONPATH=. python AtmoCantera_v1.0_GMD/scripts/paper_numbers.py

Prints, for every number quoted in the text, the value in the manuscript next
to the value recomputed from data/ and source_data/.
"""
from pathlib import Path

import numpy as np
import pandas as pd

import archive
from cantera_runner.cantera_sim.config import ENVIRONMENT_FILE, OUTPUT_FILES
from cantera_runner.examples.fixcit.case import PEAK_RATIOS_TABLE
from cantera_runner.examples.small_strato import case
from cantera_runner.examples.small_strato.analysis import (
    DAYTIME_SUN_MIN, ensemble_terminal_error, leighton_relative_error)

PAPER = Path(__file__).resolve().parents[1]
DATA, SOURCE_DATA = PAPER / "data", PAPER / "source_data"


def _row(label, paper, recomputed, fmt="{:.2f}"):
    """One line: what is quoted in the paper next to what the data give."""
    quoted = "-" if paper is None else f"{paper:g}"
    print(f"  {label:52s} {quoted:>10s} {fmt.format(recomputed):>12s}")


def stratospheric(data: Path):
    print("Sect. 3.2  Chapman + NOx")
    ens = pd.read_csv(data / archive.STRATO / case.ENSEMBLE / case.ENSEMBLE_TABLE)
    o3ss = float(ens["O3_ss"].iloc[0])
    rel = ensemble_terminal_error(ens)
    _row("steady state [O3] (molec cm-3)", 2.52e12, o3ss, "{:.3e}")
    _row("terminal error, max (%)", 0.55, 100 * rel.max())
    _row("terminal error, median (%)", 0.14, 100 * float(np.median(rel)))

    diurnal = data / archive.STRATO / case.FULL_DIURNAL
    sp = pd.read_csv(diurnal / OUTPUT_FILES["all_species"])
    sun = pd.read_csv(diurnal / ENVIRONMENT_FILE)["sun"].values
    rel = leighton_relative_error(sp, sun).values
    noon = sun >= 0.9
    dusk = (sun >= DAYTIME_SUN_MIN) & (sun < 0.3)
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


def peak_table(folder: str) -> pd.DataFrame:
    """The archived peak table of a published FIXCIT run, by its folder below data/."""
    return pd.read_csv(DATA / folder / PEAK_RATIOS_TABLE).set_index("species")


def diurnal(data: Path):
    from cantera_runner.examples.mcm_diurnal import report

    initial, pairs = report.figure_tables(data / "ensemble")
    print("Sect. 3.3  Numerical comparison with KPP")
    _row("Initial conditions", 32, len(initial), "{:d}")
    _row("Concentration pairs", 1024, len(pairs), "{:d}")
    ozone = max(abs(p["delta_ppbv"]) for p in pairs if p["species"] == "O3")
    rest = max(abs(p["delta_ppbv"]) for p in pairs if p["species"] != "O3")
    _row("Maximum absolute difference, O3 (ppbv)", 2.39e-5, ozone, "{:.3e}")
    _row("Other species, max. absolute difference (<7e-6 ppbv)", None, rest, "{:.3e}")
    print("Sect. 4.1  First 24 h of continuous integration (five single-threaded runs)")
    times = report.day_one_seconds(data / "timing")
    _row("KPP median (s)", 0.39, times["kpp"])
    _row("AtmoCantera median (s)", 2.35, times["atmo"])


def fixcit(data: Path):
    print("Sect. 3.4  FIXCIT chamber experiment (kdil = 1.2e-5 s-1, 10 s steps)")
    table = peak_table(archive.FIXCIT_IN_ARCHIVE["paper"])
    quoted = {"isoprene": 1.00, "O3": 0.997, "NO": 0.987, "NO2": 0.998, "MACR": 1.38,
              "MVK": 1.38, "HAC": 1.88, "IEPOX": 0.56, "ISOPOOH": 0.50}
    peaks = {"O3": (711.1, 5.98), "NO": (280.5, 6.66), "NO2": (527.8, 7.36)}
    for name, paper_value in quoted.items():
        _row(f"sim/obs peak ratio, {name}", paper_value, table.loc[name, "sim_obs"], "{:.3f}")
    for name, (ppbv, hour) in peaks.items():
        _row(f"simulated peak of {name} (ppbv)", ppbv, table.loc[name, "sim_peak_ppbv"], "{:.1f}")
        _row(f"time of the {name} peak (h)", hour, table.loc[name, "t_sim_peak_h"])

    nodil = peak_table(archive.FIXCIT_IN_ARCHIVE["no-dilution"])
    print("  sensitivity: no dilution")
    for name in ("HAC", "IEPOX", "MACR", "MVK"):
        _row(f"sim/obs peak ratio, {name}", {"HAC": 2.32, "IEPOX": 0.63, "MACR": 1.44, "MVK": 1.44}[name],
             nodil.loc[name, "sim_obs"], "{:.3f}")
    dt60 = peak_table(archive.FIXCIT_IN_ARCHIVE["no-dilution-60s"])
    print("  sensitivity: no dilution, 60 s steps instead of 10 s (peak change in %)")
    for name, paper_value in (("MACR", 45), ("MVK", 45), ("HAC", 45), ("IEPOX", -45), ("ISOPOOH", -45)):
        _row(name, paper_value, 100 * (dt60.loc[name, "sim_peak_ppbv"] / nodil.loc[name, "sim_peak_ppbv"] - 1.0), "{:+.1f}")


def flux(figures: Path):
    print("Sect. 3.4.4  Reaction-flux network (0-6 h mean, ppbv h-1)")
    edges = pd.read_csv(figures / "fig6_flux_edges.csv").set_index(["from", "to"])["ppbv_h"]
    for src, dst, paper_value in (("TISOPA", "ISOPBO2", 86), ("ISOPBO2", "TISOPA", 79),
                                  ("CISOPA", "ISOPBO2", 19), ("C5H8", "TISOPA", 8.2), ("C5H8", "CISOPC", 6.8),
                                  ("ISOPBOOH", "IEPOXB", 2.5), ("ISOPDOOH", "IEPOXB", 1.3)):
        _row(f"{src} -> {dst}", paper_value, edges[(src, dst)], "{:.2f}")


def main():
    print(f"{'':54s} {'paper':>10s} {'recomputed':>12s}")
    if (DATA / archive.STRATO).is_dir():
        stratospheric(DATA)
    else:
        print("Sect. 3.2  stratospheric output not found")
    print()
    diurnal(DATA / "mcm_diurnal")
    print()
    if (DATA / archive.FIXCIT_IN_ARCHIVE["paper"] / PEAK_RATIOS_TABLE).is_file():
        fixcit(DATA)
    else:
        print("Sect. 3.4  FIXCIT peak table not found")
    print()
    if (SOURCE_DATA / "fig6_flux_edges.csv").is_file():
        flux(SOURCE_DATA)


if __name__ == "__main__":
    main()
