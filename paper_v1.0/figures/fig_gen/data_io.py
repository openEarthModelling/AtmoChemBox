"""Load the §4.1 plotting-data CSVs from ../source_data/.

The source_data/ directory holds one CSV per figure (the figure's published
source data). fig_gen only reads from here and never regenerates the data.
"""
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent          # .../figures/fig_gen
SOURCE = HERE.parent / "source_data"             # .../figures/source_data
OUT = HERE.parent                                 # .../figures/

_FILES = {
    "chapman":  "fig_4_1_chapman_ss_data.csv",
    "leighton": "fig_4_2_leighton_data.csv",
    "o3":       "fig_4_3_o3_diurnal_data.csv",
    "nox":      "fig_4_4_nox_diurnal_data.csv",
    "fig5":     "fig_5_mcm_vs_fixcit_data.csv",
    "fig6":     "fig_6_flux_graph_data.csv",
}


def load(kind: str) -> pd.DataFrame:
    try:
        name = _FILES[kind]
    except KeyError as e:
        raise KeyError(f"unknown kind {e!r}; choose from {list(_FILES)}") from None
    path = SOURCE / name
    if not path.exists():
        raise FileNotFoundError(f"missing source data: {path}")
    return pd.read_csv(path)


def load_chapman()  -> pd.DataFrame: return load("chapman")
def load_leighton() -> pd.DataFrame: return load("leighton")
def load_o3()       -> pd.DataFrame: return load("o3")
def load_nox()      -> pd.DataFrame: return load("nox")
def load_fig5()     -> pd.DataFrame: return load("fig5")
def load_fig6()     -> pd.DataFrame: return load("fig6")
