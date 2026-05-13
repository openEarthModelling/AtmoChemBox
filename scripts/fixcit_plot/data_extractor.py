"""Extract species time series for Figure 4 panels from FIXCIT d789025 data."""

import os
from pathlib import Path

import numpy as np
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


def resample_species(
    df: pd.DataFrame, value_col: str, target_dt_sec: float = 60.0
) -> pd.DataFrame:
    """Resample species data using binning average to reduce high-frequency noise.

    If the original data mean interval is already >= target_dt_sec,
    the data is returned unchanged (it is already sparse enough).

    Args:
        df: DataFrame with columns ['doy', value_col].
        value_col: Name of the value column.
        target_dt_sec: Target resampling interval in seconds.

    Returns:
        Resampled DataFrame with columns ['doy', value_col].
    """
    df = df.sort_values("doy").reset_index(drop=True)

    if len(df) < 2:
        return df.copy()

    # Compute original mean time step in seconds
    dt_mean_sec = (df["doy"].diff().dropna() * 86400.0).mean()

    # If already sparse, return as-is
    if dt_mean_sec >= target_dt_sec:
        return df.copy()

    doy_start = df["doy"].min()
    doy_end = df["doy"].max()
    doy_step = target_dt_sec / 86400.0

    # Create uniform bins: [start, start+step), ...
    doy_bins = np.arange(doy_start, doy_end + doy_step, doy_step)

    values = []
    doys = []
    for i in range(len(doy_bins) - 1):
        mask = (df["doy"] >= doy_bins[i]) & (df["doy"] < doy_bins[i + 1])
        if mask.sum() > 0:
            values.append(df.loc[mask, value_col].mean())
            doys.append((doy_bins[i] + doy_bins[i + 1]) / 2)

    return pd.DataFrame({"doy": doys, value_col: values})


def smooth_all_species(
    data: dict[str, pd.DataFrame], target_dt_sec: float = 60.0
) -> dict[str, pd.DataFrame]:
    """Apply resampling to all species that are denser than target_dt_sec.

    Args:
        data: Dict from extract_figure4_data().
        target_dt_sec: Target resampling interval in seconds.

    Returns:
        Dict with resampled DataFrames.
    """
    smoothed: dict[str, pd.DataFrame] = {}
    for species_key, df in data.items():
        if species_key == "j_h2o2":
            smoothed[species_key] = df.copy()
            continue
        value_col = [c for c in df.columns if c != "doy"][0]
        smoothed[species_key] = resample_species(df, value_col, target_dt_sec)
    return smoothed


def export_to_csv(
    data: dict[str, pd.DataFrame],
    output_path: Path | str,
) -> None:
    """Export extracted data to a single long-format CSV file.

    Args:
        data: Dict mapping species_key -> DataFrame.
        output_path: Path to the output CSV file.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    for species_key, df in data.items():
        value_col = [c for c in df.columns if c != "doy"][0]
        for _, row in df.iterrows():
            rows.append(
                {
                    "species": species_key,
                    "doy": row["doy"],
                    "value": row[value_col],
                    "unit": _get_unit(value_col),
                }
            )

    pd.DataFrame(rows).to_csv(output_path, index=False, float_format="%.6f")
    print(f"Exported {len(rows)} rows to {output_path}")


def _get_unit(value_col: str) -> str:
    """Return approximate unit for a value column."""
    units = {
        "NearT_C": "degC",
        "NearRH_Percent": "percent",
        "O3_ppb": "ppbv",
        "NO_ppb": "ppbv",
        "NO2_ppb": "ppbv",
        "isoprene": "ppbv",
        "HCHO_ppb": "ppbv",
        "IEPOX": "ppbv",
        "ISOPOOH": "ppbv",
        "MAC": "ppbv",
        "MVK": "ppbv",
        "HAC": "ppbv",
        "OH_chem": "1e6_cm-3",
        "HO2_pptv": "pptv",
        "j_h2o2_1e4s": "1e-4_s-1",
    }
    return units.get(value_col, "unknown")


if __name__ == "__main__":
    data = extract_figure4_data()
    for species_key, df in data.items():
        doy_min = df["doy"].min()
        doy_max = df["doy"].max()
        print(
            f"{species_key:12s}: rows={len(df):5d},  DOY range={doy_min:.4f} -- {doy_max:.4f}"
        )

    # Export raw and smoothed CSV files
    output_dir = Path(__file__).parent / "output"
    export_to_csv(data, output_dir / "d789025_raw.csv")
    smoothed = smooth_all_species(data, target_dt_sec=60.0)
    export_to_csv(smoothed, output_dir / "d789025_smoothed.csv")

    print("\n--- Smoothed data summary ---")
    for species_key, df in smoothed.items():
        doy_min = df["doy"].min()
        doy_max = df["doy"].max()
        print(
            f"{species_key:12s}: rows={len(df):5d},  DOY range={doy_min:.4f} -- {doy_max:.4f}"
        )
