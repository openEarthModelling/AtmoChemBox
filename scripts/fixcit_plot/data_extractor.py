"""Extract species time series for Figure 4 panels from FIXCIT d789025 data."""

import os
from pathlib import Path

import pandas as pd

try:
    from icarus_loader import load_icarus_file, utc_seconds_to_doy
    from j_values import get_j_h2o2_timeseries
except ImportError:
    from scripts.fixcit_plot.icarus_loader import load_icarus_file, utc_seconds_to_doy
    from scripts.fixcit_plot.j_values import get_j_h2o2_timeseries


# Mapping: species_key -> (source_file, time_column, value_column)
SPECIES_CONFIG: dict[str, tuple[str, str, str]] = {
    "temperature": ("DataSet_1216_RHTO3NOx.txt", "Mid_UTC", "NearT_C"),
    "rh": ("DataSet_1216_RHTO3NOx.txt", "Mid_UTC", "NearRH_Percent"),
    "o3": ("DataSet_1216_RHTO3NOx.txt", "Mid_UTC", "O3_ppb"),
    "no": ("DataSet_1216_RHTO3NOx.txt", "Mid_UTC", "NO_ppb"),
    "no2": ("DataSet_1216_RHTO3NOx.txt", "Mid_UTC", "NO2_ppb"),
    "isoprene": ("DataSet_1220_PTR-TOF-MS.txt", "Time_UTC", "isoprene"),
    "hcho": ("DataSet_1217_FORM-LIF.txt", "UTC_Start", "HCHO_ppb"),
    "iepox": ("DataSet_1219_CF3O-TripleQ-CIMS.txt", "Time(s)", "IEPOX"),
    "isopooh": ("DataSet_1219_CF3O-TripleQ-CIMS.txt", "Time(s)", "ISOPOOH"),
    "macr": ("DataSet_1218_GC-FID.txt", "UTCmid", "MAC"),
    "mvk": ("DataSet_1218_GC-FID.txt", "UTCmid", "MVK"),
    "hac": ("DataSet_1221_CF3O-TOF-CIMS.txt", "Time(s)", "HAC"),
    "oh": ("DataSet_1213_GTHOS_OH.txt", "Mid_UTC", "OH_chem"),
    "ho2": ("DataSet_1214_GTHOS_HO2.txt", "Mid_UTC", "HO2_pptv"),
}


def _default_data_dir() -> Path:
    env_path = os.environ.get("FIXCIT_D789025_DATA_DIR")
    if env_path:
        return Path(env_path)
    return Path(
        "/home/zhangfan/Project/20251130_KPP2Cantera/KPP2Cantera/REPOS/cantera-simulator"
        "/data/fixcit/d789025/Datasets"
    )


def extract_figure4_data(data_dir: Path | None = None) -> dict[str, pd.DataFrame]:
    """Extract all species time series needed for Figure 4.

    Args:
        data_dir: Directory containing the raw FIXCIT d789025 dataset files.
            Defaults to the path given by the ``FIXCIT_D789025_DATA_DIR``
            environment variable, or a hard-coded repository path if unset.

    Returns:
        Dict mapping species_key -> DataFrame with at least columns
        ``['doy', '<value_column>']``.
    """
    if data_dir is None:
        data_dir = _default_data_dir()

    result: dict[str, pd.DataFrame] = {}
    file_cache: dict[Path, dict] = {}

    for species_key, (filename, time_col, value_col) in SPECIES_CONFIG.items():
        filepath = data_dir / filename

        if filepath not in file_cache:
            file_cache[filepath] = load_icarus_file(filepath)
        loaded = file_cache[filepath]
        df = loaded["data"].copy()

        # Validate expected columns exist
        missing = {time_col, value_col} - set(df.columns)
        if missing:
            raise ValueError(
                f"Species '{species_key}': missing columns {missing} in "
                f"{filename}. Available: {list(df.columns)}"
            )

        # Convert time to DOY
        df["doy"] = utc_seconds_to_doy(df[time_col])

        # Select only doy and value column, drop NaNs
        df = df[["doy", value_col]].dropna()

        result[species_key] = df

    # Add J_H2O2 timeseries
    result["j_h2o2"] = get_j_h2o2_timeseries()

    return result


if __name__ == "__main__":
    data = extract_figure4_data()
    for species_key, df in data.items():
        doy_min = df["doy"].min()
        doy_max = df["doy"].max()
        print(
            f"{species_key:12s}: rows={len(df):5d},  DOY range={doy_min:.4f} -- {doy_max:.4f}"
        )
