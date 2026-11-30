#!/usr/bin/env python3
"""Fig 4.3 — Diurnal O3 over 20 days (linear axis).

Claim: O3 shows a clean diurnal rhythm with gradual multi-day drift, evidencing
stable long-term diurnal integration of the converted mechanism.

Design: single signature series (green); night bands shaded to frame the
diurnal oscillation; linear y because the diurnal swing is modest versus the
mean.
"""
import numpy as np
import matplotlib.pyplot as plt

from style import apply_style, COLORS, save_fig, shade_night, COL_W, COL_H
import data_io


def make(out_dir: str = None):
    apply_style()
    out_dir = out_dir or str(data_io.OUT)

    df = data_io.load_o3()
    t = df["time_days"].to_numpy()
    O3 = df["O3"].to_numpy()

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    shade_night(ax, t)
    ax.plot(t, O3, color=COLORS["o3"], lw=1.0, label=r"$\mathrm{O_3}$")

    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"$[\mathrm{O_3}]$ (molec cm$^{-3}$)")
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks(np.arange(0, np.ceil(t[-1]) + 1, 2))
    ax.legend(loc="lower right")

    fig.tight_layout()
    save_fig(fig, "fig_4_3_o3_diurnal", out_dir)
    print(f"fig_4_3: O3 {O3.min():.3e} -> {O3.max():.3e} molec cm-3 over {t[-1]:.1f} d")


if __name__ == "__main__":
    make()
