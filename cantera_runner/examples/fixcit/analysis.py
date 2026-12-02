"""Derived quantities of the FIXCIT chamber benchmark: the peak mixing ratios.

Pure functions of a run directory and the observation table; nothing here
prints or writes.
"""

from pathlib import Path

import pandas as pd

from cantera_runner.cantera_sim.config import OUTPUT_FILES

from .observations import SPECIES_SUM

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
    "IEPOX": (SPECIES_SUM["iepox"], "iepox"),
    "ISOPOOH": (SPECIES_SUM["isopooh"], "isopooh"),
}


def peak_ratios(sim_dir, obs, bounds, m_air=M_AIR) -> pd.DataFrame:
    """Peak table of one run: sim peak, obs peak (ppbv), their times (h) and ratio."""
    sim = pd.read_csv(Path(sim_dir) / OUTPUT_FILES["selected_species"])
    t0, t1 = bounds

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

