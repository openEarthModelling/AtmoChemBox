"""Read FIXCIT observations and define their mapping from the Brune archive."""

from pathlib import Path

import pandas as pd


DATA = Path(__file__).resolve().parent / "data"
WIDE_CSV = DATA / "d789025_wide.csv"
PAPER_EXPERIMENT = 14

# Observation key -> (MATLAB field, units in the wide table).
FIELD_MAP = {
    "doy": ("doy", "direct"),
    "temperature": ("T", "degC"),
    "rh": ("rh", "percent"),
    "pressure": ("p", "hPa"),
    "h2o": ("wv", "direct"),
    # Photolysis J-values (all available in .mat file)
    "j_o3_o1d": ("J1", "s-1"),
    "j_o3_o3p": ("J2", "s-1"),
    "j_h2o2": ("J3", "s-1"),
    "j_no2": ("J4", "s-1"),
    "j_no3_no": ("J5", "s-1"),
    "j_no3_no2": ("J6", "s-1"),
    "j_hono": ("J7", "s-1"),
    "j_hno3": ("J8", "s-1"),
    "j_hcho_h": ("J11", "s-1"),
    "j_hcho_h2": ("J12", "s-1"),
    "j_ch3cho": ("J13", "s-1"),
    "j_ch3coch3": ("J21", "s-1"),
    "j_c3h7cho_hco": ("J15", "s-1"),
    "j_iprcho": ("J17", "s-1"),
    "j_macr_h": ("J18", "s-1"),
    "j_macr_hco": ("J19", "s-1"),
    "j_c5hpald1": ("J20", "s-1"),
    "j_mek": ("J22", "s-1"),
    "j_mvk_c2h3": ("J23", "s-1"),
    "j_mvk_co": ("J24", "s-1"),
    "j_glyox_h2": ("J31", "s-1"),
    "j_glyox_hcho": ("J32", "s-1"),
    "j_glyox_hco": ("J33", "s-1"),
    "j_mglyox": ("J34", "s-1"),
    "j_bi acet": ("J35", "s-1"),
    "j_ch3ooh": ("J41", "s-1"),
    "j_ch3no3": ("J51", "s-1"),
    "j_ic3h7no3": ("J52", "s-1"),
    "j_nc3h7no3": ("J53", "s-1"),
    "j_tc4h9no3": ("J54", "s-1"),
    "j_noa": ("J56", "s-1"),
    "j_ch3ono": ("JCH3ONO", "s-1"),
    # Species observations
    "isoprene": ("isop", "ppbv"),
    "hcho": ("hcho", "ppbv"),
    "macr": ("mac", "ppbv"),
    "mvk": ("mvk", "ppbv"),
    "hac": ("hac", "ppbv"),
    "iepox": ("iepox", "ppbv"),
    "isopooh": ("isopooh", "ppbv"),
    "oh": ("OH_chem", "pptv"),
    "ho2": ("HO2", "pptv"),
    "o3": ("o3", "ppbv"),
    "no": ("no", "ppbv"),
    "no2": ("no2", "ppbv"),
    "h2o2": ("h2o2", "pptv"),
    "co": ("co", "ppbv"),
    "hno3": ("hno3", "ppbv"),
    "pna": ("pna", "ppbv"),
    "ch3ooh": ("ch3ooh", "ppbv"),
    "acetic": ("acetic", "ppbv"),
    "hcooh": ("hcooh", "ppbv"),
    "mglyox": ("mglyox", "ppbv"),
    "ch3ono": ("ch3ono", "ppbv"),
}

SPECIES_SUM = {
    "iepox": ["IEPOXA", "IEPOXB", "IEPOXC", "HIEPOXB"],
    "isopooh": ["ISOP34OOH", "ISOPAOOH", "ISOPBOOH", "ISOPCOOH", "ISOPDOOH", "NISOPOOH"],
}


def wide_column(key: str, unit: str) -> str:
    """Column name used by both the exporter and the CSV reader."""
    name = key.replace(" ", "_")
    return name if unit == "direct" else f"{name}_{unit}"


def load_observations(path: Path = WIDE_CSV) -> dict[str, pd.DataFrame]:
    frame = pd.read_csv(path)
    keys = {wide_column(key, unit): key for key, (_, unit) in FIELD_MAP.items()}
    doy = frame["doy"].to_numpy()
    return {
        keys.get(column, column): pd.DataFrame({"doy": doy, "value": frame[column].to_numpy()})
        for column in frame
    }


def experiment_bounds(experiment: int) -> tuple[float, float]:
    """Return the limits of a one-based experiment number in decimal DOY."""
    metadata = pd.read_csv(DATA / "experiment_metadata.csv", index_col="experiment")
    if experiment not in metadata.index:
        raise ValueError(f"experiment must be in {metadata.index.min()}..{metadata.index.max()} (got {experiment})")
    row = metadata.loc[experiment]
    return float(row["t_start_doy"]), float(row["t_end_doy"])
