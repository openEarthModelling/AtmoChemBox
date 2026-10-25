#!/usr/bin/env python3
"""Generate §4.1 figures and export paired plotting-data CSVs to PAPER/figures/.

Figures:
  4.1  Chapman steady state — 20 initial values converge (constant SUN)
  4.2  Instantaneous Leighton ratio under diurnal forcing (daytime only)
  4.3  Diurnal O3 over 20 days (linear axis)
  4.4  Diurnal NO + NO2 over 20 days (log axis)

Run from the converter repo root:
  python examples/small_strato/make_figures.py
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

from analytical import leighton_ratio  # co-located

HERE = Path(__file__).resolve().parent
FIG_OUT = Path("/home/zhangfan/Project/PAPER/figures")
FIG_OUT.mkdir(parents=True, exist_ok=True)

SEC_PER_DAY = 86400.0
DAYTIME_SUN_MIN = 0.1
STYLE = "seaborn-v0_8-whitegrid"


def _save_data(df, name):
    df.to_csv(FIG_OUT / name, index=False)


def fig_4_1_chapman_ss():
    ens = pd.read_csv(HERE / "out_chapman_ensemble" / "chapman_ensemble.csv")
    t = ens["time_days"]
    run_cols = [c for c in ens.columns if c.startswith("run_")]
    O3_ss = float(ens["O3_ss"].iloc[0])

    with plt.style.context(STYLE):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        for c in run_cols:
            ax.plot(t, ens[c], color="steelblue", alpha=0.55, lw=0.9)
        ax.axhline(O3_ss, color="crimson", ls="--", lw=1.6,
                   label=rf"analytical $[\mathrm{{O_3}}]_{{ss}}={O3_ss:.2e}$")
        ax.set_yscale("log")
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"[O$_3$] (molec cm$^{-3}$)")
        ax.set_title(f"Fig. 4.1  Pure Chapman (constant SUN): "
                     f"{len(run_cols)} initial values converge to steady state")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIG_OUT / "fig_4_1_chapman_ss.pdf")
        plt.close(fig)

    _save_data(ens, "fig_4_1_chapman_ss_data.csv")
    finals = ens[run_cols].iloc[-1].values
    rel = np.abs(finals - O3_ss) / O3_ss
    print(f"fig_4_1: {len(run_cols)} runs; "
          f"max rel err vs [O3]_ss = {rel.max()*100:.3f}%, "
          f"median = {np.median(rel)*100:.3f}%")


def fig_4_2_leighton():
    sp = pd.read_csv(HERE / "out_run3_diurnal" / "all_species_concentrations.csv")
    ev = pd.read_csv(HERE / "out_run3_diurnal" / "environment_variables.csv")
    df = pd.merge(sp, ev[["time", "sun"]], on="time", how="inner")
    t = df["time"].values / SEC_PER_DAY
    sun = df["sun"].values
    R_sim = (df["NO2"] / df["NO"]).values
    R_lei = leighton_ratio(df["O3"].values, df["O"].values, sun)
    daytime = sun >= DAYTIME_SUN_MIN

    R_sim_m = np.where(daytime, R_sim, np.nan)
    R_lei_m = np.where(daytime, R_lei, np.nan)

    with plt.style.context(STYLE):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.fill_between(t, 0, 1, where=~daytime, color="lightgrey", alpha=0.5,
                        transform=ax.get_xaxis_transform())
        ax.plot(t, R_sim_m, color="steelblue", lw=1.4,
                label=r"$[\mathrm{NO_2}]/[\mathrm{NO}]$ (sim)")
        ax.plot(t, R_lei_m, color="crimson", ls="--", lw=1.4,
                label=r"Leighton $k_8[\mathrm{O_3}]/(k_9[\mathrm{O}]+k_{10}\,\mathrm{SUN})$")
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"$[\mathrm{NO_2}]/[\mathrm{NO}]$")
        ax.set_title("Fig. 4.2  Diurnal Leighton ratio (daytime; night shaded)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIG_OUT / "fig_4_2_leighton.pdf")
        plt.close(fig)

    _save_data(
        pd.DataFrame({"time_days": t, "sun": sun, "R_sim": R_sim,
                      "R_Lei": R_lei, "daytime": daytime.astype(int)}),
        "fig_4_2_leighton_data.csv",
    )
    denom = np.where(np.isfinite(R_lei_m) & (R_lei_m > 0), R_lei_m, np.nan)
    rel = np.abs(R_sim_m - R_lei_m) / denom
    print(f"fig_4_2: daytime mean |rel err| = {np.nanmean(rel)*100:.2f}%, "
          f"median = {np.nanmedian(rel)*100:.2f}%, max = {np.nanmax(rel)*100:.2f}%")


def fig_4_3_o3_diurnal():
    df = pd.read_csv(HERE / "out_run3_diurnal" / "all_species_concentrations.csv")
    t = df["time"].values / SEC_PER_DAY
    with plt.style.context(STYLE):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.plot(t, df["O3"].values, color="darkgreen", lw=1.4, label=r"O$_3$")
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"[O$_3$] (molec cm$^{-3}$)")
        ax.set_title("Fig. 4.3  Diurnal O$_3$ (20-day cycle)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIG_OUT / "fig_4_3_o3_diurnal.pdf")
        plt.close(fig)
    _save_data(pd.DataFrame({"time_days": t, "O3": df["O3"].values}),
               "fig_4_3_o3_diurnal_data.csv")
    print("fig_4_3: wrote diurnal O3")


def fig_4_4_nox_diurnal():
    df = pd.read_csv(HERE / "out_run3_diurnal" / "all_species_concentrations.csv")
    t = df["time"].values / SEC_PER_DAY
    with plt.style.context(STYLE):
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        ax.plot(t, df["NO"].values, color="steelblue", lw=1.4, label="NO")
        ax.plot(t, df["NO2"].values, color="crimson", lw=1.4, label=r"NO$_2$")
        ax.set_yscale("log")
        ax.set_ylim(1e6, 1e13)
        ax.set_xlabel("Time (days)")
        ax.set_ylabel(r"Concentration (molec cm$^{-3}$)")
        ax.set_title("Fig. 4.4  Diurnal NO$_x$ (20-day cycle, log axis)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIG_OUT / "fig_4_4_nox_diurnal.pdf")
        plt.close(fig)
    _save_data(pd.DataFrame({"time_days": t, "NO": df["NO"].values,
                             "NO2": df["NO2"].values}),
               "fig_4_4_nox_diurnal_data.csv")
    print("fig_4_4: wrote diurnal NO + NO2")


if __name__ == "__main__":
    fig_4_1_chapman_ss()
    fig_4_2_leighton()
    fig_4_3_o3_diurnal()
    fig_4_4_nox_diurnal()
    print("done all figures ->", FIG_OUT)
