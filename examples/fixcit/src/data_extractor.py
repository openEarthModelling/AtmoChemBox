"""Extract species time series for Figure 4 panels from FIXCIT d789025 data."""

from pathlib import Path

import numpy as np
import pandas as pd

from mat_loader import load_mat_data, load_metadata, load_wide_dataframe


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
    output_dir: Path | str | None = None,
) -> tuple[Path, Path]:
    """Export all main time series and metadata to CSV files.

    Produces:
    - FIX_merge_clean_d789025.csv: Wide-format (11652 rows x 98 columns)
    - FIX_merge_clean_metadata.csv: Experiment bounds and CH3ONO metadata

    Args:
        mat_path: Path to the .mat file. Defaults to DEFAULT_MAT_PATH.
        output_dir: Output directory. Defaults to examples/fixcit/results/.

    Returns:
        Tuple of (main_csv_path, metadata_csv_path).
    """
    if output_dir is None:
        output_dir = Path(__file__).parent.parent / "results"
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # --- Wide time-series CSV ---
    wide_df, units_map = load_wide_dataframe(mat_path)

    header_lines = [
        "# FIXCIT observational data - wide format",
        "# Source: Brune et al. 2024 FIXCIT campaign",
        f"# {wide_df.shape[0]} time points x {wide_df.shape[1]} fields",
        "# Column units:",
    ]
    for col in wide_df.columns:
        header_lines.append(f"#   {col}: {units_map[col]}")

    main_path = output_dir / "FIX_merge_clean_d789025.csv"
    with open(main_path, "w") as f:
        f.write("\n".join(header_lines) + "\n")
    wide_df.to_csv(main_path, mode="a", index=False, float_format="%.8e")
    print(f"Exported wide CSV: {main_path} ({wide_df.shape[0]} rows x {wide_df.shape[1]} cols)")

    # --- Metadata CSV ---
    metadata = load_metadata(mat_path)
    meta_path = output_dir / "FIX_merge_clean_metadata.csv"

    meta_rows = []
    for i in range(len(metadata["t_start"])):
        meta_rows.append({
            "experiment": i + 1,
            "t_start": metadata["t_start"][i],
            "t_end": metadata["t_end"][i],
        })
    meta_df = pd.DataFrame(meta_rows)

    ch3ono_df = pd.DataFrame({
        "ch3ono_addition": range(1, len(metadata["ch3ono_start"]) + 1),
        "ch3ono_start": metadata["ch3ono_start"],
        "ch3ono_end": metadata["ch3ono_end"],
        "ch3ono_mr": metadata["ch3ono_mr"],
    })

    with open(meta_path, "w") as f:
        f.write("# FIXCIT metadata\n")
        f.write("# Experiment bounds (fractional day of year)\n")
        meta_df.to_csv(f, index=False, float_format="%.8f")
        f.write("\n# CH3ONO addition events\n")
        ch3ono_df.to_csv(f, index=False, float_format="%.8f")
    print(f"Exported metadata CSV: {meta_path}")

    return main_path, meta_path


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

    # Wide-format CSV export
    print("\n--- Wide-format CSV export ---")
    main_csv, meta_csv = export_wide_csv()
    print(f"Main data: {main_csv}")
    print(f"Metadata:  {meta_csv}")
