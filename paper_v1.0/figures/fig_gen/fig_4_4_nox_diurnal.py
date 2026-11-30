#!/usr/bin/env python3
"""Fig 4.4 — Diurnal NO + NO2 over 20 days (linear axis, consistent with fig 4.3).

Claim: NO and NO2 cycle in anti-phase — NO peaks at midday via NO2 photolysis,
NO2 rebuilds at night — confirming correct NOx photochemistry.

Design: linear y (like fig 4.3); two series (NO solid blue, NO2 dashed red for
grayscale readability); night bands shaded. NO collapses toward zero at night
(no photolytic NO source) and is read directly on the linear axis.
"""
import numpy as np
import matplotlib.pyplot as plt

from style import apply_style, COLORS, save_fig, shade_night, COL_W, COL_H
import data_io


def make(out_dir: str = None):
    apply_style()
    out_dir = out_dir or str(data_io.OUT)

    df = data_io.load_nox()
    t = df["time_days"].to_numpy()
    NO, NO2 = df["NO"].to_numpy(), df["NO2"].to_numpy()

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    shade_night(ax, t)
    ax.plot(t, NO, color=COLORS["sim"], lw=1.0, label=r"$\mathrm{NO}$")
    ax.plot(t, NO2, color=COLORS["ref"], ls="--", lw=1.0,
            label=r"$\mathrm{NO_2}$")

    ax.set_ylim(0, max(NO.max(), NO2.max()) * 1.10)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"Concentration (molec cm$^{-3}$)")
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks(np.arange(0, np.ceil(t[-1]) + 1, 2))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99),
              ncol=2, handlelength=1.8, columnspacing=1.4,
              handletextpad=0.5, borderaxespad=0.05, fontsize=7)

    fig.tight_layout()
    save_fig(fig, "fig_4_4_nox_diurnal", out_dir)
    print(f"fig_4_4: NO {df['NO'].min():.2e}-{df['NO'].max():.2e}  "
          f"NO2 {df['NO2'].min():.2e}-{df['NO2'].max():.2e}")


if __name__ == "__main__":
    make()
