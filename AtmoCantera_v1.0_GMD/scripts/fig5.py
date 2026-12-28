"""Render manuscript figure 5 from one FIXCIT experiment-14 run.

    PYTHONPATH=. python AtmoCantera_v1.0_GMD/scripts/fig5.py [--run DIR] [--out DIR]

Writes to OUT (default regenerated/): figures/Fig5.png and figures/Fig5.pdf
(model versus observed mixing ratios of the constrained and the free-evolving
species) and source_data/fig5_mcm_vs_fixcit.csv (unsmoothed model and observation
values). RUN is a run directory of cantera_runner/examples/fixcit (default: the
paper run of the archive).

Figure 6, the species-level reaction-flux network, is drawn by ``fig6.py``
next to this script from the same run's ``all_reaction_rates.csv``. Both are
drawn at once by ``archive.py redraw``.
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

PAPER = Path(__file__).resolve().parents[1]

# Lights-on window of experiment 14 in the model input (J(NO2) > 0), hours
# after the start of the experiment window.
LIGHTS_ON = (1.11, 4.11)
OBS_STRIDE_H = 0.15     # one plotted observation per 0.15 h (about 9 min)
INORGANIC_SPECIES = ["O3", "NO", "NO2"]
SMOOTHING_WINDOW = "10min"
PANELS = [["isoprene"], INORGANIC_SPECIES, ["MACR", "MVK", "HAC"], ["IEPOX", "ISOPOOH"]]
COLORS = ["#166a9b", "#c34e19", "#008364"]
LABEL = {"isoprene": r"C$_5$H$_8$", "O3": r"O$_3$", "NO2": r"NO$_2$"}


def smooth_inorganic_curve(seconds, values):
    """Apply two centered time-window means within each lighting period."""
    elapsed = pd.to_timedelta(seconds.to_numpy(), unit="s")
    series = pd.Series(values.to_numpy(), index=elapsed)
    lighting_period = pd.cut(seconds / 3600.0, [-float("inf"), *LIGHTS_ON, float("inf")], right=False)
    periods = lighting_period.array
    for _ in range(2):
        series = series.groupby(periods, observed=True).transform(
            lambda period: period.rolling(SMOOTHING_WINDOW, center=True, closed="both", min_periods=1).mean()
        )
    return series.to_numpy()


def chamber_figure(run, source):
    """Figure 5: time series of the paper species, model lines and observations.

    ``source`` is the directory of the table with the unsmoothed input values.
    """
    run = Path(run)
    source = Path(source)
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
            curve = smooth_inorganic_curve(sim.time, values) if name in INORGANIC_SPECIES else values
            ax.plot(hours, curve, label=LABEL.get(name, name), color=color, lw=1.2)
            measured = obs[obs_key].loc[lambda d: d.doy.between(start, end)].copy()
            measured["time_h"] = (measured.doy - start) * 24.0
            shown = measured.groupby((measured.time_h / OBS_STRIDE_H).round()).first()
            ax.scatter(shown.time_h, shown.value, s=12, facecolor="none", edgecolor=color, lw=.65)
            for dataset, t, y in (("model", hours, values),
                                  ("observation", measured.time_h, measured.value)):
                plotted.append(pd.DataFrame(dict(dataset=dataset, species=name, time_h=t, ppbv=y)))
        ax.set_title(f"({letter})", loc="left", fontweight="bold")
        if keys == INORGANIC_SPECIES:
            ax.legend(loc="upper left", bbox_to_anchor=(0.19, 1), fontsize=8, frameon=False)
        else:
            ax.legend(loc="upper right", fontsize=8, frameon=False)
        ax.set_ylabel("Mixing ratio (ppbv)")
        ax.spines[["right", "top"]].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel("Time since experiment start (h)")
    axes.flat[0].add_artist(axes.flat[0].get_legend())
    axes.flat[0].legend([Line2D([], [], color="0.25"), Line2D([], [], color="0.25", marker="o",
                                                               mfc="none", ls="none")],
                        ["Model", "Observed"], loc="center right", frameon=False)
    pd.concat(plotted, ignore_index=True).to_csv(source / "fig5_mcm_vs_fixcit.csv", index=False)
    return fig


def make(out, run):
    """Write the table to OUT/source_data and the figure to OUT/figures."""
    out = Path(out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    fig = chamber_figure(run, out / "source_data")
    fig.savefig(out / "figures" / "Fig5.png", dpi=400, bbox_inches="tight")
    fig.savefig(out / "figures" / "Fig5.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Figure 5 -> {out / 'figures'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", type=Path, default=PAPER / "data" / "fixcit" / "output",
                        help="A run directory of cantera_runner/examples/fixcit (default: the paper run of the archive)")
    parser.add_argument("--out", type=Path, default=PAPER / "regenerated", help="Directory for source_data/ and figures/")
    args = parser.parse_args()
    make(args.out, args.run)


if __name__ == "__main__":
    main()
