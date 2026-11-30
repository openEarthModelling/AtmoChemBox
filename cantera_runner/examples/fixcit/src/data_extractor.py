"""Extract species time series for Figure 4 panels from FIXCIT d789025 data."""

from pathlib import Path

import numpy as np
import pandas as pd

from mat_loader import FIELD_MAP, load_mat_data, load_metadata


def extract_figure4_data(mat_path: Path | str | None = None) -> dict[str, pd.DataFrame]:
    """Extract all species time series needed for Figure 4.

    Args:
        mat_path: Path to the FIXCIT .mat file. Defaults to the path
            defined in ``mat_loader.DEFAULT_MAT_PATH``.

    Returns:
        Dict mapping species_key -> DataFrame with columns
        ``['doy', 'value']``.
    """
    return load_mat_data(mat_path)


def resample_species(
    df: pd.DataFrame, target_dt_sec: float = 60.0
) -> pd.DataFrame:
    """Resample species data using binning average to reduce high-frequency noise.

    If the original data mean interval is already >= target_dt_sec,
    the data is returned unchanged (it is already sparse enough).

    Args:
        df: DataFrame with columns ['doy', 'value'].
        target_dt_sec: Target resampling interval in seconds.

    Returns:
        Resampled DataFrame with columns ['doy', 'value'].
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
            values.append(df.loc[mask, "value"].mean())
            doys.append((doy_bins[i] + doy_bins[i + 1]) / 2)

    return pd.DataFrame({"doy": doys, "value": values})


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
        smoothed[species_key] = resample_species(df, target_dt_sec)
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
        for _, row in df.iterrows():
            rows.append(
                {
                    "species": species_key,
                    "doy": row["doy"],
                    "value": row["value"],
                }
            )

    pd.DataFrame(rows).to_csv(output_path, index=False, float_format="%.6f")
    print(f"Exported {len(rows)} rows to {output_path}")


def export_wide_csv(
    mat_path: Path | str | None = None,
    output_path: Path | str | None = None,
) -> Path:
    """Export unified wide-format CSV with human-readable column names.

    Columns are named ``<field>_<unit>`` (e.g. isoprene_ppbv, oh_pptv,
    j_h2o2_s-1, temperature_degC).  The ``doy`` column has no unit suffix.
    """
    data = load_mat_data(mat_path)

    doy = data["doy"]["value"].values
    wide: dict[str, np.ndarray] = {}

    for species_key, df in data.items():
        if species_key == "doy":
            continue
        unit = FIELD_MAP[species_key][1]
        col_name = species_key.replace(" ", "_")
        if unit != "direct":
            col_name = f"{col_name}_{unit}"
        wide[col_name] = df["value"].values

    wide_df = pd.DataFrame(wide, index=pd.Index(doy, name="doy")).reset_index()

    if output_path is None:
        output_path = Path(__file__).parent.parent / "data" / "d789025_wide.csv"
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    wide_df.to_csv(output_path, index=False, float_format="%.6f")
    print(f"Exported: {output_path} ({wide_df.shape[0]} rows x {wide_df.shape[1]} cols)")
    return output_path


# Derived inputs of the chamber simulation (see ../data/README.md)
WIDE_CSV = Path(__file__).parent.parent / "data" / "d789025_wide.csv"
METADATA_CSV = Path(__file__).parent.parent / "data" / "reference" / "experiment_metadata.csv"


def load_from_wide_csv(csv_path: Path | str | None = None) -> dict[str, pd.DataFrame]:
    """Load wide-format CSV to dict of DataFrames (same format as load_mat_data)."""
    if csv_path is None:
        csv_path = WIDE_CSV
    csv_path = Path(csv_path)

    df = pd.read_csv(csv_path)

    # Reverse map: column_name -> species_key
    reverse_map: dict[str, str] = {}
    for species_key, (_, unit) in FIELD_MAP.items():
        col_name = species_key.replace(" ", "_")
        if unit != "direct":
            col_name = f"{col_name}_{unit}"
        reverse_map[col_name] = species_key

    doy = df["doy"].values
    result: dict[str, pd.DataFrame] = {"doy": pd.DataFrame({"doy": doy, "value": doy})}
    for col in df.columns:
        if col == "doy":
            continue
        key = reverse_map.get(col, col)
        result[key] = pd.DataFrame({"doy": doy, "value": df[col].values})

    print(f"Loaded {len(result)} fields from {csv_path.name} ({len(df)} rows)")
    return result


def get_experiment_bounds_from_csv(csv_path: Path | str | None = None) -> list[tuple[float, float]]:
    """Read experiment time bounds from metadata CSV."""
    if csv_path is None:
        csv_path = METADATA_CSV
    csv_path = Path(csv_path)
    df = pd.read_csv(csv_path)
    return list(zip(df["t_start_doy"].tolist(), df["t_end_doy"].tolist()))


if __name__ == "__main__":
    csv_path = export_wide_csv()
    print(f"\nDone. Output: {csv_path}")
