#!/usr/bin/env python3
"""Generate §4.1 figures (4.1 Chapman SS, 4.2 Leighton, 4.3 diurnal)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG_OUT = Path("/home/zhangfan/Project/PAPER/figures")
FIG_OUT.mkdir(parents=True, exist_ok=True)

# rate constants (CGS, T=270 K)
k1, k2, k3, k4 = 2.643e-10, 8.018e-17, 6.120e-4, 1.576e-15
k8, k9, k10 = 6.062e-15, 1.069e-11, 1.289e-2
SUN = 1.0

SEC_PER_DAY = 86400.0


def _tail_mean(series, frac=0.1):
    n = max(1, int(len(series) * frac))
    return float(np.mean(series.iloc[-n:]))


def fig_4_1_chapman_ss():
    df = pd.read_csv(HERE / "out_run1_constant_chapman" / "all_species_concentrations.csv")
    t_day = df["time"] / SEC_PER_DAY
    O2 = _tail_mean(df["O2"])
    O3_ss = SUN * np.sqrt(k1 * k2 * O2**2 / (k3 * k4))
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(t_day, df["O3"], label=r"$[\mathrm{O_3}]$ (AtmoCantera)")
    ax.axhline(O3_ss, color="r", ls="--", label=rf"analytical $[\mathrm{{O_3}}]_{{ss}}={O3_ss:.2e}$")
    ax.set_xlabel("Time (days)"); ax.set_ylabel(r"[O$_3$] (molec cm$^{-3}$)")
    ax.set_title("Fig. 4.1  Pure Chapman, constant SUN — convergence to steady state")
    ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG_OUT / "fig_4_1_chapman_ss.pdf"); plt.close(fig)


def fig_4_2_leighton():
    df = pd.read_csv(HERE / "out_run2_constant_full" / "all_species_concentrations.csv")
    t_day = df["time"] / SEC_PER_DAY
    ratio_sim = df["NO2"] / df["NO"]
    ratio_formula = k8 * df["O3"] / (k9 * df["O"] + k10 * SUN)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(t_day, ratio_sim, label=r"$[\mathrm{NO_2}]/[\mathrm{NO}]$ (sim)")
    ax.plot(t_day, ratio_formula, color="r", ls="--", label=r"Leighton $k_8[\mathrm{O_3}]/(k_9[\mathrm{O}]+k_{10})$")
    ax.set_xlabel("Time (days)"); ax.set_ylabel(r"$[\mathrm{NO_2}]/[\mathrm{NO}]$")
    ax.set_title("Fig. 4.2  Full mechanism, constant SUN — Leighton ratio")
    ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG_OUT / "fig_4_2_leighton.pdf"); plt.close(fig)


def fig_4_3_diurnal():
    df = pd.read_csv(HERE / "out_run3_diurnal" / "all_species_concentrations.csv")
    t_day = df["time"] / SEC_PER_DAY
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(t_day, df["O3"], label="O$_3$")
    ax.plot(t_day, df["NO"], label="NO")
    ax.plot(t_day, df["NO2"], label="NO$_2$")
    ax.set_xlabel("Time (days)"); ax.set_ylabel("Concentration (molec cm$^{-3}$)")
    ax.set_yscale("log")
    # NO collapses to the solver floor (~1e-67) at night (no photolysis source);
    # floor the view so the diurnal cycle is readable rather than spanning 75 decades.
    ax.set_ylim(1e6, 1e13)
    ax.set_title("Fig. 4.3  Full mechanism, diurnal SUN — 3-day O$_3$/NO$_x$ cycle")
    ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG_OUT / "fig_4_3_diurnal.pdf"); plt.close(fig)


if __name__ == "__main__":
    fig_4_1_chapman_ss(); print("wrote fig_4_1_chapman_ss.pdf")
    fig_4_2_leighton();   print("wrote fig_4_2_leighton.pdf")
    fig_4_3_diurnal();    print("wrote fig_4_3_diurnal.pdf")
