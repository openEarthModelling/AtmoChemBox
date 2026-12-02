"""Render manuscript figure 4 from one FIXCIT experiment-14 run.

    PYTHONPATH=. python AtmoCantera_v1.0_GMD/scripts/fig4.py <run directory>

Writes Fig4.png and Fig4.pdf (model versus observed mixing ratios of the
constrained and the free-evolving species) and fig4_mcm_vs_fixcit.csv (the
plotted values).

Figure 5, the species-level reaction-flux network, is drawn by ``fig5.py``
next to this script from the same run's ``all_reaction_rates.csv``.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from cantera_runner.cantera_sim.config import OUTPUT_FILES
from cantera_runner.examples.fixcit.analysis import M_AIR, SPECIES
from cantera_runner.examples.fixcit.observations import (
    PAPER_EXPERIMENT, experiment_bounds, load_observations,
)

# Lights-on window of experiment 14 in the model input (J(NO2) > 0), hours
# after the start of the experiment window.
LIGHTS_ON = (1.11, 4.11)
OBS_STRIDE_H = 0.15     # one plotted observation per 0.15 h (about 9 min)
PANELS = [["isoprene"], ["O3", "NO", "NO2"], ["MACR", "MVK", "HAC"], ["IEPOX", "ISOPOOH"]]
COLORS = ["#166a9b", "#c34e19", "#008364"]
LABEL = {"isoprene": r"C$_5$H$_8$", "O3": r"O$_3$", "NO2": r"NO$_2$"}


def chamber_figure(run, out=None, source=None):
    """Figure 4: time series of the paper species, model lines and observations.

    ``out`` is the directory of the figure and ``source`` that of the table.
    ``source`` defaults to ``out``, and ``out`` to the run directory.
    """
    run = Path(run)
    out = Path(out) if out else run
    source = Path(source) if source else out
    source.mkdir(parents=True, exist_ok=True)
    sim = pd.read_csv(run / OUTPUT_FILES["selected_species"])
    obs = load_observations()
    start, end = experiment_bounds(PAPER_EXPERIMENT)
    hours = sim.time / 3600.0

    fig, axes = plt.subplots(2, 2, figsize=(8, 5.7), sharex=True, layout="constrained")
    plotted = []
    for ax, keys, letter in zip(axes.flat, PANELS, "abcd"):
        # lights-off periods behind the data
        for lo, hi in ((hours.iloc[0], LIGHTS_ON[0]), (LIGHTS_ON[1], hours.iloc[-1])):
            ax.axvspan(lo, hi, color="0.93", lw=0, zorder=0)
        for color, name in zip(COLORS, keys):
            components, obs_key = SPECIES[name]
            values = sim[components].sum(axis=1) * 1e9 / M_AIR
            ax.plot(hours, values, label=LABEL.get(name, name), color=color, lw=1.2)
            measured = obs[obs_key].loc[lambda d: d.doy.between(start, end)].copy()
            measured["time_h"] = (measured.doy - start) * 24.0
            shown = measured.groupby((measured.time_h / OBS_STRIDE_H).round()).first()
            ax.scatter(shown.time_h, shown.value, s=12, facecolor="none", edgecolor=color, lw=.65)
            for dataset, t, y in (("model", hours, values),
                                  ("observation", measured.time_h, measured.value)):
                plotted.append(pd.DataFrame(dict(dataset=dataset, species=name, time_h=t, ppbv=y)))
        ax.set_title(f"({letter})", loc="left", fontweight="bold")
        ax.legend(loc="upper right", fontsize=8, frameon=False)
        ax.set_ylabel("Mixing ratio (ppbv)")
        ax.spines[["right", "top"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel("Time since experiment start (h)")
    axes.flat[0].add_artist(axes.flat[0].get_legend())
    axes.flat[0].legend([Line2D([], [], color="0.25"), Line2D([], [], color="0.25", marker="o",
                                                               mfc="none", ls="none")],
                        ["Model", "Observed"], loc="center right", frameon=False)
    pd.concat(plotted, ignore_index=True).to_csv(source / "fig4_mcm_vs_fixcit.csv", index=False)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Run directory holding selected_species_concentrations.csv")
    parser.add_argument("--out", type=Path, default=None,
                        help="Directory for Fig4.png and Fig4.pdf (default: the run directory)")
    parser.add_argument("--source", type=Path, default=None,
                        help="Directory for fig4_mcm_vs_fixcit.csv (default: the directory of the figure)")
    args = parser.parse_args()
    out = args.out or args.run
    out.mkdir(parents=True, exist_ok=True)
    fig = chamber_figure(args.run, out, args.source)
    fig.savefig(out / "Fig4.png", dpi=400, bbox_inches="tight")
    fig.savefig(out / "Fig4.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out / 'Fig4.png'}")
