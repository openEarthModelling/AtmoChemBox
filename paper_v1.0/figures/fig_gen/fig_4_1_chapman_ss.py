#!/usr/bin/env python3
"""Fig 4.1 — Pure-Chapman steady-state convergence (constant SUN).

Claim: the Cantera integration of the pure-Chapman cycle converges, from 20
widely-spread initial [O3], to the analytical steady state
[O3]ss = SUN * sqrt(k1*k2*[O2]^2 / (k3*k4)).

Design: log y is required because the initial values span orders of magnitude;
the 20 runs are a single ensemble (one neutral-blue family, not 20 colours);
the analytical [O3]ss is the hero reference (red dashed) with the convergence
error reported in-panel.
"""
import numpy as np
import matplotlib.pyplot as plt

from style import apply_style, COLORS, save_fig, COL_W, COL_H
import data_io


def make(out_dir: str = None):
    apply_style()
    out_dir = out_dir or str(data_io.OUT)

    df = data_io.load_chapman()
    t = df["time_days"].to_numpy()
    runs = [c for c in df.columns if c.startswith("run_")]
    O3_ss = float(df["O3_ss"].iloc[0])

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    for c in runs:
        ax.plot(t, df[c].to_numpy(), color=COLORS["ens"], alpha=0.45, lw=0.7)
    ax.axhline(O3_ss, color=COLORS["ref"], ls="--", lw=1.2,
               label=r"analytical $[\mathrm{O_3}]_{ss}$")

    ax.set_yscale("log")
    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"$[\mathrm{O_3}]$ (molec cm$^{-3}$)")
    ax.set_xlim(0, t[-1])
    ax.set_xticks(np.arange(0, t[-1] + 1, 5))
    ax.legend(loc="lower right")

    finals = df[runs].iloc[-1].to_numpy()
    rel = np.abs(finals - O3_ss) / O3_ss
    ax.text(0.98, 0.98,
            f"n = {len(runs)} initial values\n"
            rf"analytical $[\mathrm{{O_3}}]_{{ss}}$ = {O3_ss:.2e}" + " molec cm$^{-3}$\n"
            f"max rel. err. = {rel.max() * 100:.2f}%\n"
            f"median = {np.median(rel) * 100:.2f}%",
            transform=ax.transAxes, va="top", ha="right", fontsize=6.5,
            color=COLORS["txt"],
            bbox=dict(boxstyle="round,pad=0.3", fc="white",
                      ec=COLORS["night"], lw=0.6, alpha=0.9))

    fig.tight_layout()
    save_fig(fig, "fig_4_1_chapman_ss", out_dir)
    print(f"fig_4_1: n={len(runs)}  [O3]ss={O3_ss:.3e}  "
          f"max rel err {rel.max() * 100:.3f}%  median {np.median(rel) * 100:.3f}%")


if __name__ == "__main__":
    make()
