"""Figure 4. Matched KPP and AtmoCantera concentrations in the diurnal box."""

import json
from collections import defaultdict
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, MaxNLocator, NullLocator
import numpy as np

from cantera_runner.examples.mcm_diurnal import benchmark, report

LABELS = {"O3": "O₃", "NO": "NO", "NO2": "NO₂", "C5H8": "Isoprene", "OH": "OH", "HO2": "HO₂",
          "ISOPOOH": "ISOPOOH", "IEPOX": "IEPOX"}
STYLE = {
    "font.family": ["Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.65,
    "xtick.major.width": 0.65, "ytick.major.width": 0.65, "xtick.major.size": 3,
    "ytick.major.size": 3, "legend.frameon": False, "axes.titlepad": 5,
}


def groups(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[row[key]].append(row)
    return result


def values(rows, key):
    return np.array([float(row[key]) for row in rows])


def panel(ax, letter, title):
    ax.set_title(title, loc="left", fontweight="bold")
    ax.text(-0.12, 1.08, letter, fontweight="bold", fontsize=10, transform=ax.transAxes)


def grid(ax, axis="y"):
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color="#DDE1E4", lw=0.5)


def draw_initial_conditions(axes, sampled, bounds):
    species = ("O3", "NO", "NO2", "C5H8")
    for ax, name in zip(axes, species):
        lower, upper = bounds[name]
        key = f"{name}_ppbv"
        x = np.sort(values(sampled, key))
        ax.axvspan(lower, upper, color="#EDF5F5", zorder=0)
        offsets = np.where(np.arange(len(x)) % 2 == 0, -0.08, 0.08)
        ax.scatter(x, offsets, color="#007E87", s=13, zorder=2)
        pad = 0.028 * (upper - lower)
        ticks = MaxNLocator(7).tick_values(lower, upper)
        ax.set(xlim=(lower - pad, upper + pad), ylim=(-0.33, 0.33),
               xticks=ticks[(ticks >= lower) & (ticks <= upper)], yticks=[])
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="x", labelsize=7)
        ax.text(-0.035, 0.48, LABELS[name], ha="right", va="center", transform=ax.transAxes)


def draw_ensemble_agreement(axes, rows, *, first_panel="b"):
    floor = 1e-9
    time_styles = {
        3: ("#00737B", "o"),
        9: ("#355E9A", "s"),
        15: ("#A84D29", "^"),
        21: ("#645481", "D"),
    }
    cases = {row["case"] for row in rows}
    by_species = groups(rows, "species")
    for i, (ax, name) in enumerate(zip(axes, LABELS)):
        records = by_species[name]
        linear = name == "O3"
        actual = np.concatenate([values(records, key) for key in ("kpp_ppbv", "atmo_ppbv")])
        if linear:
            low, high = actual.min(), actual.max()
            limits = (max(0, low - 0.06 * (high - low)), high + 0.06 * (high - low))
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(MaxNLocator(4))
        else:
            low = max(floor, actual.min()) / 1.45
            high = max(floor * 2, actual.max() * 1.45)
            limits = (low, high)
            ax.set(xscale="log", yscale="log")
            exponents = np.arange(np.ceil(np.log10(low)), np.floor(np.log10(high)) + 1, dtype=int)
            stride = max(1, int(np.ceil(len(exponents) / 4)))
            ticks = exponents[::stride]
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(FixedLocator(10.0**ticks))
                axis.set_minor_locator(NullLocator())
            labels = [r"$10^{" + str(exp) + "}$" for exp in ticks]
            ax.set_xticklabels(labels)
            ax.set_yticklabels(labels)
            n_at_floor = sum(max(float(r["kpp_ppbv"]), float(r["atmo_ppbv"])) <= floor for r in records)
            if n_at_floor:
                ax.text(0.06, 0.94, f"{n_at_floor} pairs at floor",
                        transform=ax.transAxes, va="top", fontsize=6.5, color="#495057")
        ax.plot(limits, limits, color="#6C7378", lw=0.8, ls=(0, (3, 2)), zorder=1)
        for hour, (color, symbol) in time_styles.items():
            selected = [row for row in records if int(row["time_s"]) == 3600 * hour]
            assert {row["case"] for row in selected} == cases and len(selected) == len(cases)
            x, y = [values(selected, key) for key in ("kpp_ppbv", "atmo_ppbv")]
            if not linear:
                x, y = np.maximum(x, floor), np.maximum(y, floor)
            ax.scatter(x, y, edgecolors=color, marker=symbol, s=14, facecolors="none",
                       linewidths=0.7, alpha=0.78, zorder=3)
        ax.set(xlim=limits, ylim=limits, aspect="equal")
        ax.tick_params(labelsize=7, pad=2)
        panel(ax, chr(ord(first_panel) + i), LABELS[name])
        grid(ax, "both")

    reference = Line2D([], [], color="#6C7378", lw=0.8, ls=(0, (3, 2)), label="1:1 line")
    legend = [Line2D([], [], color=color, marker=marker, ls="none", markerfacecolor="none",
                     markersize=4, label=f"{hour:02d}:00") for hour, (color, marker) in time_styles.items()]
    return [*legend, reference]


def label_ensemble_agreement(fig, handles, *, plot_top, plot_center, footer_scale=1.0, label_x=0.025):
    fig.legend(handles=handles, loc="upper center", title="Local solar time",
               bbox_to_anchor=(0.55, plot_top), ncol=5, columnspacing=1.25)
    fig.supxlabel("KPP concentration (ppbv)", x=0.56, y=0.067 * footer_scale, fontsize=9)
    fig.supylabel("AtmoCantera concentration (ppbv)", x=label_x, y=plot_center, fontsize=9)
    fig.text(0.56, 0.027 * footer_scale, r"Plotting floor: $10^{-9}$ ppbv", ha="center", fontsize=7)


def plot_ensemble_comparison(initial_rows, pairs, bounds):
    width, height = 7.2, 6.2
    scatter_scale = 3.9 / height
    fig = plt.figure(figsize=(width, height))
    figure_columns = {"left": 0.128, "right": 0.986, "wspace": 0.45}
    initial = fig.add_gridspec(4, 1, left=0.128, right=0.986, bottom=0.696, top=0.950, hspace=1.12)
    scatter = fig.add_gridspec(2, 4, bottom=0.165 * scatter_scale, top=0.85 * scatter_scale,
                               hspace=0.35, **figure_columns)
    draw_initial_conditions([fig.add_subplot(spec) for spec in initial], initial_rows, bounds)
    fig.text(0.109, 0.977, "a", va="top", fontweight="bold", fontsize=10)
    fig.text(0.56, 0.647, "Initial concentration (ppbv)", ha="center", fontsize=9)
    handles = draw_ensemble_agreement([fig.add_subplot(spec) for spec in scatter], pairs)
    label_ensemble_agreement(fig, handles, plot_top=0.995 * scatter_scale,
                             plot_center=0.51 * scatter_scale, footer_scale=scatter_scale, label_x=0.058)

    return fig


def make(out, ensemble):
    source, figures = out / "source_data", out / "figures"
    for directory in (source, figures):
        directory.mkdir(parents=True, exist_ok=True)
    initial, pairs = report.figure_tables(ensemble)
    bounds = json.loads((ensemble / "settings.json").read_text())["sampled_bounds_ppbv"]
    benchmark.dump_rows(source / "fig4_initial_conditions.csv", initial)
    benchmark.dump_rows(source / "fig4_concentration_pairs.csv", pairs)
    with mpl.rc_context(STYLE):
        fig = plot_ensemble_comparison(initial, pairs, bounds)
        fig.savefig(figures / "Fig4.png", dpi=320)
        fig.savefig(figures / "Fig4.pdf")
        plt.close(fig)
    print(f"Figure 4 -> {figures}")
