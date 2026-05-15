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
    / "paper_data"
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
    "j_h2o2": ("J3", "s-1"),
    "j_no2": ("J4", "s-1"),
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
}

J_FIELDS = [
    "J3", "J4", "J5", "J6", "J1", "J2", "J7", "J8",
    "J11", "J12", "J13", "J14", "J15", "J16", "J17", "J18",
    "J19", "J20", "J21", "J22", "J23", "J24",
    "J31", "J32", "J33", "J34", "J35", "J41",
    "J51", "J52", "J53", "J54", "J55", "J56", "JCH3ONO",
]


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
    if mat_path is None:
        mat_path = DEFAULT_MAT_PATH
    mat_path = Path(mat_path)

    data = loadmat(str(mat_path), squeeze_me=True, struct_as_record=False)
    fxc = data["fxc"]

    # Build a flat dict of all field arrays
    field_arrays: dict[str, np.ndarray] = {}
    for field_name in fxc._fieldnames:
        arr = np.array(getattr(fxc, field_name))
        # Ensure 1-D float array
        arr = np.asarray(arr, dtype=float).ravel()
        field_arrays[field_name] = arr

    # J-value anomaly filter: any J > 1.0 s^-1 -> 0
    for j_field in J_FIELDS:
        if j_field in field_arrays:
            arr = field_arrays[j_field]
            arr[arr > 1.0] = 0.0
            field_arrays[j_field] = arr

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
    if mat_path is None:
        mat_path = DEFAULT_MAT_PATH
    mat_path = Path(mat_path)

    data = loadmat(str(mat_path), squeeze_me=True, struct_as_record=False)
    fxc = data["fxc"]

    t_start = np.asarray(fxc.t_start, dtype=float).ravel()
    t_end = np.asarray(fxc.t_end, dtype=float).ravel()

    # Filter out NaN entries
    valid = ~np.isnan(t_start) & ~np.isnan(t_end)
    t_start = t_start[valid]
    t_end = t_end[valid]

    return list(zip(t_start.tolist(), t_end.tolist()))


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
