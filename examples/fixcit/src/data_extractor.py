"""Extract species time series for Figure 4 panels from FIXCIT d789025 data."""

from pathlib import Path

import numpy as np
import pandas as pd

from mat_loader import load_mat_data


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


if __name__ == "__main__":
    data = extract_figure4_data()
    for species_key, df in data.items():
        doy_min = df["doy"].min()
        doy_max = df["doy"].max()
        print(
            f"{species_key:12s}: rows={len(df):5d},  DOY range={doy_min:.4f} -- {doy_max:.4f}"
        )

    # Export raw and smoothed CSV files
    output_dir = Path(__file__).parent.parent / "output"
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
