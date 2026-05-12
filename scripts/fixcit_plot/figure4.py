"""Generate Figure 4 (12-panel time series) for FIXCIT d789025."""

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


try:
    from data_extractor import extract_figure4_data
except ImportError:
    from scripts.fixcit_plot.data_extractor import extract_figure4_data


def _filter_range(df, xcol="doy", xmin=21.9, xmax=22.3):
    """Return dataframe rows where xcol is within [xmin, xmax]."""
    return df[(df[xcol] >= xmin) & (df[xcol] <= xmax)]


def plot_figure4():
    data = extract_figure4_data()

    # --- OH unit check ----------------------------------------------------
    oh_vals = data["oh"]["OH_chem"]
    oh_min = oh_vals.min()
    oh_max = oh_vals.max()
    oh_mean = oh_vals.mean()
    print(f"OH_chem min={oh_min:.4e}, max={oh_max:.4e}, mean={oh_mean:.4e}")

    if oh_max > 1e3:
        # raw molec/cm3 -> divide by 1e6
        oh_factor = 1e-6
        oh_label = "OH (10⁶ cm⁻³)"
    elif oh_max > 10:
        # probably already in 10^6 cm^-3
        oh_factor = 1.0
        oh_label = "OH (10⁶ cm⁻³)"
    else:
        # values ~0.1–1, likely already in 10^6 cm^-3 or ppt-like
        oh_factor = 1.0
        oh_label = "OH (10⁶ cm⁻³)"

    fig = plt.figure(figsize=(12, 16))
    gs = GridSpec(6, 2, figure=fig, hspace=0.08, wspace=0.15)

    # Panel mapping: left column a-f, right column g-l
    panels = {
        "a": fig.add_subplot(gs[0, 0]),
        "b": fig.add_subplot(gs[1, 0]),
        "c": fig.add_subplot(gs[2, 0]),
        "d": fig.add_subplot(gs[3, 0]),
        "e": fig.add_subplot(gs[4, 0]),
        "f": fig.add_subplot(gs[5, 0]),
        "g": fig.add_subplot(gs[0, 1]),
        "h": fig.add_subplot(gs[1, 1]),
        "i": fig.add_subplot(gs[2, 1]),
        "j": fig.add_subplot(gs[3, 1]),
        "k": fig.add_subplot(gs[4, 1]),
        "l": fig.add_subplot(gs[5, 1]),
    }

    xlim = (21.9, 22.3)
    lw = 1.5

    # ------------------------------------------------------------------
    # Panel a: J_H2O2, T, H2O
    ax = panels["a"]
    df_j = _filter_range(data["j_h2o2"])
    ax.plot(df_j["doy"], df_j["j_h2o2_1e4s"], "k-", lw=lw)
    ax.set_ylabel("J$_{H2O2}$ (10⁻⁴ s⁻¹)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("a", loc="left", fontweight="bold")

    # Twin for Temperature (red)
    ax_t = ax.twinx()
    df_t = _filter_range(data["temperature"])
    ax_t.plot(df_t["doy"], df_t["NearT_C"], "r-", lw=lw)
    ax_t.set_ylabel("T (°C)", color="red")
    ax_t.tick_params(axis="y", labelcolor="red")

    # Second twin for H2O fraction = RH/10 (blue, offset)
    ax_h2o = ax.twinx()
    ax_h2o.spines["right"].set_position(("axes", 1.15))
    df_rh = _filter_range(data["rh"])
    ax_h2o.plot(df_rh["doy"], df_rh["NearRH_Percent"] / 10.0, "b-", lw=lw)
    ax_h2o.set_ylabel("H₂O fraction (%×10)", color="blue")
    ax_h2o.tick_params(axis="y", labelcolor="blue")

    # ------------------------------------------------------------------
    # Panel b: Isoprene
    ax = panels["b"]
    df = _filter_range(data["isoprene"])
    ax.plot(df["doy"], df["isoprene"], "k-", lw=lw)
    ax.set_ylabel("Isoprene (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("b", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel c: HCHO
    ax = panels["c"]
    df = _filter_range(data["hcho"])
    ax.plot(df["doy"], df["HCHO_ppb"], "k-", lw=lw)
    ax.set_ylabel("HCHO (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("c", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel d: IEPOX
    ax = panels["d"]
    df = _filter_range(data["iepox"])
    ax.plot(df["doy"], df["IEPOX"], "k-", lw=lw)
    ax.set_ylabel("IEPOX (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("d", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel e: MACR
    ax = panels["e"]
    df = _filter_range(data["macr"])
    ax.plot(df["doy"], df["MAC"], "k-", lw=lw)
    ax.set_ylabel("MACR (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("e", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel f: OH
    ax = panels["f"]
    df = _filter_range(data["oh"])
    ax.plot(df["doy"], df["OH_chem"] * oh_factor, "k-", lw=lw)
    ax.set_ylabel(oh_label)
    ax.set_xlim(xlim)
    ax.set_xlabel("day")
    ax.set_title("f", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel g: NO
    ax = panels["g"]
    df = _filter_range(data["no"])
    ax.plot(df["doy"], df["NO_ppb"], "k-", lw=lw)
    ax.set_ylabel("NO (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("g", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel h: O3
    ax = panels["h"]
    df = _filter_range(data["o3"])
    ax.plot(df["doy"], df["O3_ppb"], "k-", lw=lw)
    ax.set_ylabel("O₃ (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("h", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel i: ISOPOOH
    ax = panels["i"]
    df = _filter_range(data["isopooh"])
    ax.plot(df["doy"], df["ISOPOOH"], "k-", lw=lw)
    ax.set_ylabel("ISOPOOH (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("i", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel j: HAC
    ax = panels["j"]
    df = _filter_range(data["hac"])
    ax.plot(df["doy"], df["HAC"], "k-", lw=lw)
    ax.set_ylabel("HAC (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("j", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel k: MVK
    ax = panels["k"]
    df = _filter_range(data["mvk"])
    ax.plot(df["doy"], df["MVK"], "k-", lw=lw)
    ax.set_ylabel("MVK (ppbv)")
    ax.set_xlim(xlim)
    ax.tick_params(labelbottom=False)
    ax.set_title("k", loc="left", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel l: HO2
    ax = panels["l"]
    df = _filter_range(data["ho2"])
    ax.plot(df["doy"], df["HO2_pptv"], "k-", lw=lw)
    ax.set_ylabel("HO₂ (pptv)")
    ax.set_xlim(xlim)
    ax.set_xlabel("day")
    ax.set_title("l", loc="left", fontweight="bold")

    fig.suptitle(
        "FIXCIT d789025 — Jan 21, 2014 low-NO experiment (observations only)",
        fontsize=14,
        y=0.995,
    )

    plt.savefig("figure4_d789025.png", dpi=200, bbox_inches="tight")
    plt.savefig("figure4_d789025.pdf", bbox_inches="tight")
    print("Saved figure4_d789025.png and figure4_d789025.pdf")


if __name__ == "__main__":
    plot_figure4()
