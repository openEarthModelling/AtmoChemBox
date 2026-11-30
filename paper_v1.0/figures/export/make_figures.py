#!/usr/bin/env python3
"""Generate §4.1 figures and export paired plotting-data CSVs to PAPER/figures/.

Figures:
  4.1  Chapman steady state — 20 initial values converge (constant SUN)
  4.2  Instantaneous Leighton ratio under diurnal forcing (daytime only)
  4.3  Diurnal O3 over 20 days (linear axis)
  4.4  Diurnal NO + NO2 over 20 days (log axis)

Run from the PAPER repo root:
  python code/stratospheric_sec4-1/make_figures.py
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

from analytical import leighton_ratio  # co-located

PUB_RCPARAMS = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 7,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.8,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
}

PAPER_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PAPER_ROOT / "data" / "stratospheric"
IMAGE_DIR = PAPER_ROOT / "figures" / "images"
SOURCE_DIR = PAPER_ROOT / "figures" / "source_data"

plt.rcParams.update(PUB_RCPARAMS)

SEC_PER_DAY = 86400.0
DAYTIME_SUN_MIN = 0.1
STYLE = "seaborn-v0_8-whitegrid"


def _ensure_dirs(image_dir=IMAGE_DIR, source_dir=SOURCE_DIR):
    image_dir.mkdir(parents=True, exist_ok=True)
    source_dir.mkdir(parents=True, exist_ok=True)


def _save_data(df, name, source_dir=SOURCE_DIR):
    source_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(source_dir / name, index=False)


def _save_figure(fig, stem, image_dir=IMAGE_DIR):
    image_dir.mkdir(parents=True, exist_ok=True)
    base = image_dir / stem
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    fig.savefig(base.with_suffix(".tiff"), dpi=600, bbox_inches="tight")


def fig_4_1_chapman_ss(data_dir=DATA_DIR, image_dir=IMAGE_DIR, source_dir=SOURCE_DIR):
    ens = pd.read_csv(data_dir / "chapman_ensemble" / "chapman_ensemble.csv")
    t = ens["time_days"]
    run_cols = [c for c in ens.columns if c.startswith("run_")]
    O3_ss = float(ens["O3_ss"].iloc[0])
    finals = ens[run_cols].iloc[-1].values
    rel = np.abs(finals - O3_ss) / O3_ss
    terminal_error_percent = rel.max() * 100.0

    with plt.style.context([STYLE, PUB_RCPARAMS]):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        for c in run_cols:
            ax.plot(t, ens[c], color="steelblue", alpha=0.55, lw=0.9)
        ax.axhline(O3_ss, color="crimson", ls="--", lw=1.6,
                   label=rf"analytical $[\mathrm{{O_3}}]_{{ss}}={O3_ss:.2e}$")
        ax.set_yscale("log")
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"[O$_3$] (molec cm$^{-3}$)")
        ax.set_xlim(0, 8)
        ax.text(0.02, 0.96, f"{len(run_cols)} initial O$_3$ values",
                transform=ax.transAxes, va="top", ha="left", fontsize=7)
        ax.text(0.98, 0.08,
                f"30 d terminal error: max {terminal_error_percent:.3f}%",
                transform=ax.transAxes, va="bottom", ha="right", fontsize=7)
        ax.legend()
        fig.tight_layout()
        _save_figure(fig, "fig_4_1_chapman_ss", image_dir)
        plt.close(fig)

    _save_data(ens, "fig_4_1_chapman_ss_data.csv", source_dir=source_dir)
    print(f"fig_4_1: {len(run_cols)} runs; "
          f"max rel err vs [O3]_ss = {rel.max()*100:.3f}%, "
          f"median = {np.median(rel)*100:.3f}%")


def fig_4_2_leighton(data_dir=DATA_DIR, image_dir=IMAGE_DIR, source_dir=SOURCE_DIR):
    sp = pd.read_csv(data_dir / "full_diurnal" / "all_species_concentrations.csv")
    ev = pd.read_csv(data_dir / "full_diurnal" / "environment_variables.csv")
    df = pd.merge(sp, ev[["time", "sun"]], on="time", how="inner")
    t = df["time"].values / SEC_PER_DAY
    sun = df["sun"].values
    R_sim = (df["NO2"] / df["NO"]).values
    R_lei = leighton_ratio(df["O3"].values, df["O"].values, sun)
    daytime = sun >= DAYTIME_SUN_MIN

    R_sim_m = np.where(daytime, R_sim, np.nan)
    R_lei_m = np.where(daytime, R_lei, np.nan)
    denom = np.where(np.isfinite(R_lei_m) & (R_lei_m > 0), R_lei_m, np.nan)
    rel = np.abs(R_sim_m - R_lei_m) / denom
    rel_percent = 100.0 * rel

    with plt.style.context([STYLE, PUB_RCPARAMS]):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.fill_between(t, 0, 1, where=~daytime, color="lightgrey", alpha=0.5,
                        transform=ax.get_xaxis_transform())
        ax.plot(t, R_sim_m, color="steelblue", lw=1.4,
                label=r"$[\mathrm{NO_2}]/[\mathrm{NO}]$ (sim)")
        ax.plot(t, R_lei_m, color="crimson", ls="--", lw=1.4,
                label=r"Leighton $k_8[\mathrm{O_3}]/(k_9[\mathrm{O}]+k_{10}\,\mathrm{SUN})$")
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"$[\mathrm{NO_2}]/[\mathrm{NO}]$")
        ax_err = ax.inset_axes([0.62, 0.16, 0.32, 0.24])
        ax_err.plot(t, rel_percent, color="0.25", lw=0.8)
        ax_err.set_ylim(0, min(70, np.nanmax(rel_percent) * 1.1))
        ax_err.set_ylabel("|err| %", fontsize=6)
        ax_err.tick_params(labelsize=6)
        ax.legend()
        fig.tight_layout()
        _save_figure(fig, "fig_4_2_leighton", image_dir)
        plt.close(fig)

    _save_data(
        pd.DataFrame({"time_days": t, "sun": sun, "R_sim": R_sim,
                      "R_Lei": R_lei, "daytime": daytime.astype(int)}),
        "fig_4_2_leighton_data.csv",
        source_dir=source_dir,
    )
    print(f"fig_4_2: daytime mean |rel err| = {np.nanmean(rel)*100:.2f}%, "
          f"median = {np.nanmedian(rel)*100:.2f}%, max = {np.nanmax(rel)*100:.2f}%")


def fig_4_3_o3_diurnal(data_dir=DATA_DIR, image_dir=IMAGE_DIR, source_dir=SOURCE_DIR):
    df = pd.read_csv(data_dir / "full_diurnal" / "all_species_concentrations.csv")
    t = df["time"].values / SEC_PER_DAY
    with plt.style.context([STYLE, PUB_RCPARAMS]):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.plot(t, df["O3"].values, color="darkgreen", lw=1.4, label=r"O$_3$")
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"[O$_3$] (molec cm$^{-3}$)")
        ax.text(0.02, 0.96, "20-day simulation under diurnal forcing",
                transform=ax.transAxes, va="top", ha="left", fontsize=7)
        ax.legend()
        fig.tight_layout()
        _save_figure(fig, "fig_4_3_o3_diurnal", image_dir)
        plt.close(fig)
    _save_data(pd.DataFrame({"time_days": t, "O3": df["O3"].values}),
               "fig_4_3_o3_diurnal_data.csv", source_dir=source_dir)
    print("fig_4_3: wrote diurnal O3")


def fig_4_4_nox_diurnal(data_dir=DATA_DIR, image_dir=IMAGE_DIR, source_dir=SOURCE_DIR):
    df = pd.read_csv(data_dir / "full_diurnal" / "all_species_concentrations.csv")
    t = df["time"].values / SEC_PER_DAY
    positive = df[["NO", "NO2"]].where(df[["NO", "NO2"]] > 0).stack()
    low = 10 ** np.floor(np.log10(positive.quantile(0.01)))
    high = 10 ** np.ceil(np.log10(positive.max()))
    annotate_solver_floor = low < 1e-20
    if annotate_solver_floor:
        low = 1e-20
    with plt.style.context([STYLE, PUB_RCPARAMS]):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.plot(t, df["NO"].values, color="steelblue", lw=1.4, label="NO")
        ax.plot(t, df["NO2"].values, color="crimson", lw=1.4, label=r"NO$_2$")
        ax.set_yscale("log")
        ax.set_ylim(low, high)
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"Concentration (molec cm$^{-3}$)")
        ax.text(0.02, 0.88, "20-day simulation under diurnal forcing",
                transform=ax.transAxes, va="top", ha="left", fontsize=7)
        if annotate_solver_floor:
            ax.text(0.02, 0.08, "nighttime NO collapses to solver floor",
                    transform=ax.transAxes, va="bottom", ha="left", fontsize=7)
        ax.legend()
        fig.tight_layout()
        _save_figure(fig, "fig_4_4_nox_diurnal", image_dir)
        plt.close(fig)
    _save_data(pd.DataFrame({"time_days": t, "NO": df["NO"].values,
                             "NO2": df["NO2"].values}),
               "fig_4_4_nox_diurnal_data.csv", source_dir=source_dir)
    print("fig_4_4: wrote diurnal NO + NO2")


def main(data_dir=DATA_DIR, image_dir=IMAGE_DIR, source_dir=SOURCE_DIR):
    _ensure_dirs(image_dir, source_dir)
    fig_4_1_chapman_ss(data_dir, image_dir, source_dir)
    fig_4_2_leighton(data_dir, image_dir, source_dir)
    fig_4_3_o3_diurnal(data_dir, image_dir, source_dir)
    fig_4_4_nox_diurnal(data_dir, image_dir, source_dir)
    print("done all figures ->", image_dir)


if __name__ == "__main__":
    main()
