#!/usr/bin/env python3
"""Fig 4.2 — Diurnal [NO]/[NO2] and its analytical prediction (continuous).

Claim: over a 20-day diurnal cycle the simulated [NO]/[NO2] tracks the
analytical prediction (k9[O] + J_NO2)/(k8[O3]) — the reciprocal of the Leighton
ratio — peaking at midday and collapsing to ~0 at night, validating
NOx-photolysis coupling.

Why the reciprocal: [NO]/[NO2] is bounded and varies smoothly with sunlight, so
the full diurnal trace is a continuous sequence of bells (midday peak ~6) that
fall to ~0 at night — unlike [NO2]/[NO], which diverges as SUN -> 0.

Continuity: 1/R_sim = NO/NO2 is clean and finite at every timestep (NO is never
exactly zero in the data), so the simulated curve is continuous across all 20
days. 1/R_Lei -> 0 at night (numerator -> 0); tiny negative numerical noise from
the divergent raw R_Lei is clipped to 0. The agreement metric is reported over
daytime only (sun >= 0.1), where the comparison is meaningful.

Design: night bands shaded for reference; sim (blue solid) vs analytical
(red dashed); linear y with compact data-driven upper limit.
"""
import numpy as np
import matplotlib.pyplot as plt

from style import apply_style, COLORS, save_fig, shade_night, COL_W, COL_H
import data_io


def make(out_dir: str = None):
    apply_style()
    out_dir = out_dir or str(data_io.OUT)

    df = data_io.load_leighton()
    t = df["time_days"].to_numpy()
    sun = df["sun"].to_numpy()
    day = sun >= 0.1  # for the agreement metric + night shading only

    # Continuous [NO]/[NO2] over the FULL cycle (no masking):
    #   1/R_sim = NO/NO2 is clean everywhere and -> 0 at night (NO -> 0).
    #   1/R_Lei -> 0 at night; clip tiny negative numerical noise to 0.
    inv_sim = 1.0 / df["R_sim"].to_numpy()
    inv_lei = np.maximum(1.0 / df["R_Lei"].to_numpy(), 0.0)

    fig, ax = plt.subplots(figsize=(COL_W, COL_H))
    shade_night(ax, t, is_night=~day)
    ax.plot(t, inv_sim, color=COLORS["sim"], lw=1.0,
            label="simulated")
    ax.plot(t, inv_lei, color=COLORS["ref"], ls="--", lw=1.0,
            label="analytical")

    ax.set_ylim(0, max(inv_sim.max(), inv_lei.max()) * 1.02)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel(r"$[\mathrm{NO}]/[\mathrm{NO_2}]$")
    ax.set_xlim(t[0], t[-1])
    ax.set_xticks(np.arange(0, np.ceil(t[-1]) + 1, 2))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99),
              ncol=2, handlelength=1.6, columnspacing=1.0,
              handletextpad=0.45, borderaxespad=0.05)

    # Agreement metric: daytime only (meaningful comparison region).
    denom = np.where(day & (inv_lei > 0), inv_lei, np.nan)
    rel = np.abs(inv_sim - inv_lei) / denom
    fig.tight_layout()
    save_fig(fig, "fig_4_2_leighton", out_dir)
    print(f"fig_4_2 ([NO]/[NO2], continuous): daytime mean |rel err| "
          f"{np.nanmean(rel) * 100:.2f}%  median {np.nanmedian(rel) * 100:.2f}%  "
          f"max {np.nanmax(rel) * 100:.2f}%")


if __name__ == "__main__":
    make()
