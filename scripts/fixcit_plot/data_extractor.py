"""Extract species time series for Figure 4 panels from FIXCIT d789025 data."""

from pathlib import Path
import pandas as pd

from scripts.fixcit_plot.icarus_loader import load_icarus_file, utc_seconds_to_doy

DATA_DIR = Path("/home/zhangfan/Project/20251130_KPP2Cantera/KPP2Cantera/REPOS/cantera-simulator/data/fixcit/d789025/Datasets")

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


def extract_figure4_data() -> dict[str, pd.DataFrame]:
    """Extract all species time series needed for Figure 4.

    Returns a dict mapping species_key -> DataFrame with at least
    columns ['doy', '<value_column>'].
    """
    result: dict[str, pd.DataFrame] = {}

    for species_key, (filename, time_col, value_col) in SPECIES_CONFIG.items():
        filepath = DATA_DIR / filename
        loaded = load_icarus_file(filepath)
        df = loaded["data"].copy()

        # Convert time to DOY
        df["doy"] = utc_seconds_to_doy(df[time_col])

        # Select only doy and value column, drop NaNs
        df = df[["doy", value_col]].dropna()

        result[species_key] = df

    return result


if __name__ == "__main__":
    data = extract_figure4_data()
    for species_key, df in data.items():
        doy_min = df["doy"].min()
        doy_max = df["doy"].max()
        print(
            f"{species_key:12s}: rows={len(df):5d},  DOY range={doy_min:.4f} -- {doy_max:.4f}"
        )
