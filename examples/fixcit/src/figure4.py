"""Generate Figure 4 (14-panel time series) for FIXCIT d789025.

Each panel shows exactly one variable.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.gridspec import GridSpec


def load_from_csv(csv_path: Path | str) -> dict[str, pd.DataFrame]:
    """Load species data from a long-format CSV file.

    Returns a dict mapping species_key -> DataFrame with columns
    ['doy', 'value'].
    """
    csv_path = Path(csv_path)
    df = pd.read_csv(csv_path)

    data: dict[str, pd.DataFrame] = {}
    for species_key in df["species"].unique():
        sub = df.loc[df["species"] == species_key, ["doy", "value"]].copy()
        data[species_key] = sub.reset_index(drop=True)
    return data


def _filter_range(df, xcol="doy", xmin=21.9, xmax=22.3):
    """Return dataframe rows where xcol is within [xmin, xmax]."""
    return df[(df[xcol] >= xmin) & (df[xcol] <= xmax)]


def plot_figure4(data: dict[str, pd.DataFrame] | None = None):
    if data is None:
        from data_extractor import extract_figure4_data
        data = extract_figure4_data()
        print("Loaded data from .mat file")

    # --- OH unit check --------------------------------------------------------
    oh_vals = data["oh"]["value"]
    oh_min = oh_vals.min()
    oh_max = oh_vals.max()
    oh_mean = oh_vals.mean()
    print(f"OH_chem min={oh_min:.4e}, max={oh_max:.4e}, mean={oh_mean:.4e}")

    if oh_max > 1e3:
        oh_factor = 1e-6
        oh_label = "OH (10⁶ cm⁻³)"
    else:
        oh_factor = 1.0
        oh_label = "OH (10⁶ cm⁻³)"

    # 14 panels: 7 rows × 2 columns
    fig = plt.figure(figsize=(12, 20))
    gs = GridSpec(7, 2, figure=fig, hspace=0.30, wspace=0.25)

    panels = {
        "a": fig.add_subplot(gs[0, 0]),   # J_H2O2
        "b": fig.add_subplot(gs[0, 1]),   # Temperature
        "c": fig.add_subplot(gs[1, 0]),   # H2O (RH)
        "d": fig.add_subplot(gs[1, 1]),   # Isoprene
        "e": fig.add_subplot(gs[2, 0]),   # HCHO
        "f": fig.add_subplot(gs[2, 1]),   # IEPOX
        "g": fig.add_subplot(gs[3, 0]),   # MACR
        "h": fig.add_subplot(gs[3, 1]),   # OH
        "i": fig.add_subplot(gs[4, 0]),   # NO
        "j": fig.add_subplot(gs[4, 1]),   # O3
        "k": fig.add_subplot(gs[5, 0]),   # ISOPOOH
        "l": fig.add_subplot(gs[5, 1]),   # HAC
        "m": fig.add_subplot(gs[6, 0]),   # MVK
        "n": fig.add_subplot(gs[6, 1]),   # HO2
    }

    xlim = (21.9, 22.3)
    lw = 1.5

    # ------------------------------------------------------------------
    # Panel a: J_H2O2
    ax = panels["a"]
    df_j = _filter_range(data["j_h2o2"])
    ax.plot(df_j["doy"], df_j["value"] * 1e4, "k-", lw=lw)
    ax.set_ylabel("J$_{H2O2}$ (10⁻⁴ s⁻¹)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("a", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel b: Temperature
    ax = panels["b"]
    df_t = _filter_range(data["temperature"])
    ax.plot(df_t["doy"], df_t["value"], "r-", lw=lw)
    ax.set_ylabel("T (°C)", color="red")
    ax.tick_params(axis="y", labelcolor="red")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("b", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel c: H2O (from RH)
    ax = panels["c"]
    df_rh = _filter_range(data["rh"])
    ax.plot(df_rh["doy"], df_rh["value"] / 10.0, "b-", lw=lw)
    ax.set_ylabel("H₂O fraction (%×10)", color="blue")
    ax.tick_params(axis="y", labelcolor="blue")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("c", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel d: Isoprene
    ax = panels["d"]
    df = _filter_range(data["isoprene"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("Isoprene (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("d", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel e: HCHO
    ax = panels["e"]
    df = _filter_range(data["hcho"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("HCHO (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("e", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel f: IEPOX
    ax = panels["f"]
    df = _filter_range(data["iepox"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("IEPOX (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("f", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel g: MACR
    ax = panels["g"]
    df = _filter_range(data["macr"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("MACR (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("g", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel h: OH
    ax = panels["h"]
    df = _filter_range(data["oh"])
    ax.plot(df["doy"], df["value"] * oh_factor, "k-", lw=lw)
    ax.set_ylabel(oh_label)
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("h", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel i: NO
    ax = panels["i"]
    df = _filter_range(data["no"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("NO (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("i", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel j: O3
    ax = panels["j"]
    df = _filter_range(data["o3"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("O₃ (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("j", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel k: ISOPOOH
    ax = panels["k"]
    df = _filter_range(data["isopooh"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("ISOPOOH (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("k", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel l: HAC
    ax = panels["l"]
    df = _filter_range(data["hac"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("HAC (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("l", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel m: MVK
    ax = panels["m"]
    df = _filter_range(data["mvk"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("MVK (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("m", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # ------------------------------------------------------------------
    # Panel n: HO2
    ax = panels["n"]
    df = _filter_range(data["ho2"])
    ax.plot(df["doy"], df["value"], "k-", lw=lw)
    ax.set_ylabel("HO₂ (pptv)")
    ax.set_xlim(xlim)
    ax.set_title("n", loc="left", fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.4)

    # x-axis label on bottom row only
    for label in ("m", "n"):
        panels[label].set_xlabel("day")

    fig.suptitle(
        "FIXCIT d789025 — Jan 21, 2014 low-NO experiment (observations only)",
        fontsize=14,
        y=0.995,
    )

    results_dir = Path(__file__).parent.parent / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    plt.savefig(results_dir / "figure4_d789025.png", dpi=200, bbox_inches="tight")
    plt.savefig(results_dir / "figure4_d789025.pdf", bbox_inches="tight")
    print("Saved figure4_d789025.png and figure4_d789025.pdf")


if __name__ == "__main__":
    plot_figure4()
