"""Load FIXCIT .mat data into pandas DataFrames.

Reads the MATLAB 5.0 format .mat file from Brune et al. 2024,
extracts the ``fxc`` struct fields, and returns a dict mapping
species_key -> DataFrame with columns ``['doy', 'value']``.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat


DEFAULT_MAT_PATH = (
    Path(__file__).parent.parent
    / "data"
    / "brune2024"
    / "brune-et-al-focused-isoprene-experiment-at-the-california-institute-of-technology-fixcit-photochemical-box-modeling-2024"
    / "input-file-matlab"
    / "FIX_merge_clean_20200629_20240525_rev.mat"
)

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
    # Additional species for constrained simulation
    "co": ("co", "ppbv"),
    "hno3": ("hno3", "ppbv"),
    "pna": ("pna", "ppbv"),
    "ch3ooh": ("ch3ooh", "ppbv"),
    "acetic": ("acetic", "ppbv"),
    "hcooh": ("hcooh", "ppbv"),
    "mglyox": ("mglyox", "ppbv"),
    "ch3ono": ("ch3ono", "ppbv"),
}

J_FIELDS = [
    "J3", "J4", "J5", "J6", "J1", "J2", "J7", "J8",
    "J11", "J12", "J13", "J14", "J15", "J16", "J17", "J18",
    "J19", "J20", "J21", "J22", "J23", "J24",
    "J31", "J32", "J33", "J34", "J35", "J41",
    "J51", "J52", "J53", "J54", "J55", "J56", "JCH3ONO",
]

MAIN_SERIES_LENGTH = 11652

NO_CLAMP_FIELDS = frozenset({
    "doy",
    "T", "CellTempAvg", "neart", "fart",
    "C3F6FlowMeter_On", "FIXBagFlag", "NOFlowMeter_On",
    "UVflag", "lamps", "filter_exp", "flag_o3_ohsi", "flag_propane",
    "chx",
    "isop_cd",
})

UNIT_MAP: dict[str, str] = {
    # Time
    "doy": "day_of_year",
    # Environment
    "T": "degC", "rh": "percent", "p": "hPa", "wv": "mixing_ratio",
    "CellTempAvg": "K", "CellPressAvgCorr": "hPa",
    # Near/far variants
    "M_near": "molec_cm-3", "M_far": "molec_cm-3",
    "es_near": "percent", "es_far": "percent",
    "wv_near": "mixing_ratio", "wv_far": "mixing_ratio",
    "neart": "degC", "nearrh": "percent",
    "fart": "degC", "farrh": "percent",
    "O3H2Oint_near": "ppbv", "O3H2Oint_far": "ppbv",
    # Photolysis J-values
    "J1": "s-1", "J2": "s-1", "J3": "s-1", "J4": "s-1",
    "J5": "s-1", "J6": "s-1", "J7": "s-1", "J8": "s-1",
    "J11": "s-1", "J12": "s-1", "J13": "s-1", "J14": "s-1",
    "J15": "s-1", "J16": "s-1", "J17": "s-1", "J18": "s-1",
    "J19": "s-1", "J20": "s-1", "J21": "s-1", "J22": "s-1",
    "J23": "s-1", "J24": "s-1",
    "J31": "s-1", "J32": "s-1", "J33": "s-1", "J34": "s-1",
    "J35": "s-1", "J41": "s-1",
    "J51": "s-1", "J52": "s-1", "J53": "s-1", "J54": "s-1",
    "J55": "s-1", "J56": "s-1", "JCH3ONO": "s-1",
    # Species observations
    "isop": "ppbv", "hcho": "ppbv", "mac": "ppbv",
    "mvk": "ppbv", "hac": "ppbv", "iepox": "ppbv",
    "isopooh": "ppbv", "OH_chem": "pptv", "HO2": "pptv",
    "o3": "ppbv", "no": "ppbv", "no2": "ppbv", "h2o2": "pptv",
    # Additional species
    "acetic": "ppbv", "apinene": "ppbv", "ch3ono": "ppbv",
    "ch3ooh": "ppbv", "co": "ppbv", "glyc": "ppbv",
    "hcooh": "ppbv", "hno3": "ppbv", "hoch2cho": "ppbv",
    "isop_cd": "ppbv", "isopn": "ppbv", "m22c4": "ppbv",
    "mboo2": "ppbv", "mglyox": "ppbv", "mhp": "ppbv",
    "pinal": "ppbv", "pna": "ppbv",
    # Instrument/flags
    "es": "percent", "HO2i": "pptv",
    "OHUVAvg": "V", "OH_int": "pptv", "OH_wave": "pptv",
    "UVflag": "flag", "lamps": "flag", "chx": "count",
    "filter_exp": "flag", "flag_o3_ohsi": "flag", "flag_propane": "flag",
    "C3F6FlowMeter_On": "flag", "FIXBagFlag": "flag", "NOFlowMeter_On": "flag",
}

COL_ORDER = [
    # Time
    "doy",
    # Environment
    "T", "rh", "p", "wv", "CellTempAvg", "CellPressAvgCorr",
    # Near/far variants
    "M_near", "M_far", "es_near", "es_far", "wv_near", "wv_far",
    "neart", "nearrh", "fart", "farrh", "O3H2Oint_near", "O3H2Oint_far",
    # Photolysis J-values (numerical order)
    "J1", "J2", "J3", "J4", "J5", "J6", "J7", "J8",
    "J11", "J12", "J13", "J14", "J15", "J16", "J17", "J18",
    "J19", "J20", "J21", "J22", "J23", "J24",
    "J31", "J32", "J33", "J34", "J35", "J41",
    "J51", "J52", "J53", "J54", "J55", "J56", "JCH3ONO",
    # Species observations
    "isop", "hcho", "mac", "mvk", "hac", "iepox", "isopooh",
    "OH_chem", "HO2", "o3", "no", "no2", "h2o2",
    # Additional species
    "acetic", "apinene", "ch3ono", "ch3ooh", "co", "glyc",
    "hcooh", "hno3", "hoch2cho", "isop_cd", "isopn", "m22c4",
    "mboo2", "mglyox", "mhp", "pinal", "pna",
    # Instrument/flags
    "es", "HO2i", "OHUVAvg", "OH_int", "OH_wave", "UVflag",
    "lamps", "chx", "filter_exp", "flag_o3_ohsi", "flag_propane",
    "C3F6FlowMeter_On", "FIXBagFlag", "NOFlowMeter_On",
]


def _load_raw_field_arrays(
    mat_path: Path | str | None = None,
) -> tuple[dict[str, np.ndarray], object]:
    """Load all field arrays from the .mat file.

    Returns:
        Tuple of (field_arrays dict, raw fxc struct).
        J-value anomaly filter (> 1.0 s-1 -> 0) is already applied.
    """
    if mat_path is None:
        mat_path = DEFAULT_MAT_PATH
    mat_path = Path(mat_path)

    data = loadmat(str(mat_path), squeeze_me=True, struct_as_record=False)
    fxc = data["fxc"]

    field_arrays: dict[str, np.ndarray] = {}
    for field_name in fxc._fieldnames:
        arr = np.asarray(getattr(fxc, field_name), dtype=float).ravel()
        field_arrays[field_name] = arr

    for j_field in J_FIELDS:
        if j_field in field_arrays:
            arr = field_arrays[j_field]
            arr[arr > 1.0] = 0.0
            field_arrays[j_field] = arr

    return field_arrays, fxc


def load_mat_data(mat_path: Path | str | None = None) -> dict[str, pd.DataFrame]:
    """Load species time series from the FIXCIT .mat file.

    Args:
        mat_path: Path to the .mat file. Defaults to ``DEFAULT_MAT_PATH``.

    Returns:
        Dict mapping species_key -> DataFrame with columns ``['doy', 'value']``.
        The ``doy`` column comes from ``fxc.doy`` (already filtered by
        ``filter_expi == 1`` in the MATLAB struct).  J-value anomalies
        (values > 1.0 s⁻¹) are zeroed, and negative values are clamped
        to 0 for all species except ``doy``.
    """
    field_arrays, _fxc = _load_raw_field_arrays(mat_path)

    result: dict[str, pd.DataFrame] = {}
    for species_key, (mat_field, _unit) in FIELD_MAP.items():
        if mat_field not in field_arrays:
            raise KeyError(
                f"FIELD_MAP maps '{species_key}' -> '{mat_field}' but "
                f"'{mat_field}' is not present in the .mat file"
            )

        values = field_arrays[mat_field].copy()

        # Clamp negative values to 0 for all fields except doy
        if species_key != "doy":
            values[values < 0] = 0.0

        df = pd.DataFrame({"doy": field_arrays["doy"].copy(), "value": values})
        result[species_key] = df

    return result


def get_experiment_bounds(mat_path: Path | str | None = None) -> list[tuple[float, float]]:
    """Return experiment time bounds from the .mat file.

    Args:
        mat_path: Path to the .mat file. Defaults to ``DEFAULT_MAT_PATH``.

    Returns:
        List of ``(t_start, t_end)`` tuples in fractional DOY.
    """
    field_arrays, _fxc = _load_raw_field_arrays(mat_path)

    t_start = field_arrays["t_start"]
    t_end = field_arrays["t_end"]

    # Filter out NaN entries
    valid = ~np.isnan(t_start) & ~np.isnan(t_end)
    t_start = t_start[valid]
    t_end = t_end[valid]

    return list(zip(t_start.tolist(), t_end.tolist()))


def load_wide_dataframe(
    mat_path: Path | str | None = None,
) -> tuple[pd.DataFrame, dict[str, str]]:
    """Load ALL main time-series fields into a single wide DataFrame.

    Args:
        mat_path: Path to the .mat file. Defaults to DEFAULT_MAT_PATH.

    Returns:
        Tuple of (wide_df, units_map).
        - wide_df: DataFrame with rows indexed by time. Column names are
          the raw MATLAB field names (e.g. 'doy', 'T', 'J1', 'isop').
        - units_map: Dict mapping column name -> unit string.
    """
    field_arrays, _fxc = _load_raw_field_arrays(mat_path)

    columns: dict[str, np.ndarray] = {}
    for name, arr in field_arrays.items():
        if len(arr) != MAIN_SERIES_LENGTH:
            continue
        values = arr.copy()
        if name not in NO_CLAMP_FIELDS:
            values[values < 0] = 0.0
        columns[name] = values

    wide_df = pd.DataFrame(columns)

    # Reorder columns to logical grouping
    ordered = [c for c in COL_ORDER if c in wide_df.columns]
    remaining = [c for c in wide_df.columns if c not in ordered]
    wide_df = wide_df[ordered + remaining]

    units_map = {col: UNIT_MAP.get(col, "unknown") for col in wide_df.columns}
    return wide_df, units_map


def load_metadata(
    mat_path: Path | str | None = None,
) -> dict[str, np.ndarray]:
    """Load metadata arrays from the .mat file.

    Returns:
        Dict with keys: t_start, t_end (experiment bounds),
        ch3ono_start, ch3ono_end, ch3ono_mr (CH3ONO addition metadata).
    """
    field_arrays, _fxc = _load_raw_field_arrays(mat_path)
    return {
        "t_start": field_arrays["t_start"],
        "t_end": field_arrays["t_end"],
        "ch3ono_start": field_arrays["ch3ono_start"],
        "ch3ono_end": field_arrays["ch3ono_end"],
        "ch3ono_mr": field_arrays["ch3ono_mr"],
    }


if __name__ == "__main__":
    data = load_mat_data()
    print(f"Loaded {len(data)} species")
    for species_key, df in data.items():
        print(
            f"  {species_key:12s}: rows={len(df):5d},  "
            f"DOY={df['doy'].min():.4f} -- {df['doy'].max():.4f},  "
            f"value min={df['value'].min():.4e}, max={df['value'].max():.4e}"
        )

    bounds = get_experiment_bounds()
    print(f"\nExperiment bounds: {len(bounds)} experiments")
    for i, (t0, t1) in enumerate(bounds, start=1):
        print(f"  Exp {i:2d}: DOY {t0:.4f} -- {t1:.4f}")

    wide_df, units_map = load_wide_dataframe()
    print(f"\nWide DataFrame: {wide_df.shape[0]} rows x {wide_df.shape[1]} cols")
    print(f"Columns: {list(wide_df.columns)}")

    metadata = load_metadata()
    print(f"\nMetadata: {len(metadata['t_start'])} experiments, "
          f"{len(metadata['ch3ono_start'])} CH3ONO additions")
