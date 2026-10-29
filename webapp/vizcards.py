"""Unified visualization cards — the pure query/plot layer of MechBox Explorer.

One card is the query *runs x species/concepts -> one line per combination*
(spec, "Visualization cards"): 1 run x N species explores a mechanism,
N runs x 1 concept compares mechanisms, any mix is allowed.

Design decisions (Task 7):

- **Native axes.** Every run keeps its own ``t_s`` grid — runs with
  different saveat (600 s diurnal vs 1800 s frozen) and different lengths
  are plotted and exported side by side with **no interpolation and no
  reindexing** (Review Focus 3).  ``export_csv`` returns long-format CSV
  *text* (each series on its own grid); nothing here writes to disk.
- **Mech-free concept resolution.** The card only receives run DataFrames
  via ``data_fn``.  A pick that names a column of the run's own CSV is used
  verbatim (raw passthrough); otherwise, when the pick is a crosswalk
  concept, the concept's per-mechanism species that actually exists in that
  run's columns wins — the run's species naming identifies the mechanism,
  which is exactly what :func:`resolve_selection` does when the caller
  knows the ``mech``.  Unresolvable (run, pick) combinations are skipped,
  so one exotic pick never blanks the card.
- **Fixed palette order by series identity.** Per-series colors come from
  the validated reference categorical palette (dataviz skill,
  ``references/palette.md``; slot order is the CVD-safe ordering, dark
  steps by default because the app is dark by default).  A series keyed by
  ``(run_id, species)`` is assigned the next free slot the first time it is
  seen and *keeps it for the session* — adding or removing other series
  never repaints the survivors, and the same series has the same color in
  every card.  Past the 8 palette slots the hue wraps and the line dash
  changes (secondary encoding), with the legend and hover tooltips as the
  standing relief; the "small" view is the many-series escape.
- Species names are used verbatim — never case-normalized, never
  bool-coerced (``NO`` is a string everywhere; project YAML trap).
- Legend-click mute is Bokeh's default ``Legend.click_policy`` and hover is
  a standard curve-level tool; the ``log_y`` toggle is the card's
  log/linear companion.

Session-only state: the two module-level caches below (crosswalk, color
slots) live in memory; cards persist nothing to disk.
"""

from __future__ import annotations

from dataclasses import dataclass

import holoviews as hv
import numpy as np
import pandas as pd
import panel as pn
import param
from panel.viewable import Viewable

#: Display units (plan Global Constraints).  CSV values are mol/m³.
UNITS = ("ppb", "molec_cm3", "mol_m3")

#: Axis/tooltip label per unit.
UNIT_LABELS = {"ppb": "ppb", "molec_cm3": "molec/cm³", "mol_m3": "mol/m³"}

#: 1 mol/m³ = 6.02214076e17 molecules/cm³ (Avogadro / 1e6).
MOLEC_PER_CM3_PER_MOL_M3 = 6.02214076e17

#: Ideal-gas constants behind the ppb conversion (matches the worker's
#: ``C_AIR = P0/(R_GAS·T)``): standard pressure and the gas constant.
P0_PA = 101325.0
R_GAS = 8.314462618

# Fixed reference categorical palette, validated with the dataviz skill's
# checker in BOTH modes (adjacent-pair CVD and normal-vision floors pass;
# light slots 3/4/5 are sub-3:1 by design — legend + hover + CSV export are
# the relief).  Dark steps are the default because the app is dark default.
SERIES_COLORS_DARK = (
    "#3987e5",  # blue
    "#d95926",  # orange
    "#199e70",  # aqua
    "#c98500",  # yellow
    "#d55181",  # magenta
    "#008300",  # green
    "#9085e9",  # violet
    "#e66767",  # red
)
SERIES_COLORS_LIGHT = (
    "#2a78d6",
    "#eb6834",
    "#1baf7a",
    "#eda100",
    "#e87ba4",
    "#008300",
    "#6250d6",
    "#e34948",
)
SERIES_COLORS = SERIES_COLORS_DARK

#: Line-dash cycle — disambiguates hue reuse beyond the 8 palette slots.
SERIES_DASHES = ("solid", "dashed", "dotted", "dashdot", "dotdash")

#: Session cache of the real crosswalk (``webapp.scenario.load_crosswalk``).
_CROSSWALK: dict[str, dict[str, str]] | None = None

#: Session-stable series -> palette-slot map (fixed order by identity).
_SERIES_SLOT: dict[tuple[str, str], int] = {}

_BOKEH_EXTENSION_LOADED = False


# ------------------------------------------------------------ pure functions


def read_run_csv(path) -> pd.DataFrame:
    """Read one worker run CSV (``t_s,<SPECIES>...`` values in mol/m³).

    Columns come back verbatim — species casing (``NO`` vs ``no``) is
    preserved and ``M_eff_*`` carrier columns are kept for callers that
    want them; filtering is :func:`picker_species`'s job.
    """
    return pd.read_csv(path)


def convert(values, unit: str, c_air: float = 40.875) -> np.ndarray:
    """Convert mol/m³ values to ``unit`` (plan Global Constraints).

    ``ppb``      — ``x / c_air * 1e9`` (mole fraction -> parts per billion)
    ``molec_cm3``— ``x * 6.02214076e17``
    ``mol_m3``   — the identity

    Any other unit raises ``ValueError``.

    ``c_air`` defaults to 40.875 mol/m³ (``P0/(R_GAS·T)`` at 298.15 K).
    """
    arr = np.asarray(values, dtype=float)
    if unit == "ppb":
        return arr / c_air * 1.0e9
    if unit == "molec_cm3":
        return arr * MOLEC_PER_CM3_PER_MOL_M3
    if unit == "mol_m3":
        return arr
    raise ValueError(f"unknown unit {unit!r}; expected one of {UNITS}")


def c_air_at(temperature_k: float) -> float:
    """Air concentration (mol/m³) at :data:`P0_PA` — ideal gas.

    The ``c_air`` a ppb conversion needs for a run at ``temperature_k``
    (``convert``'s fixed default 40.875 is this at 298.15 K).
    """
    return P0_PA / (R_GAS * temperature_k)


def picker_species(df: pd.DataFrame) -> list[str]:
    """Picker-eligible species: columns minus ``t_s`` and ``M_eff_*`` carriers.

    Order follows the CSV; names are returned verbatim.
    """
    return [
        str(col)
        for col in df.columns
        if col != "t_s" and not str(col).startswith("M_eff_")
    ]


def resolve_selection(mech: str, pick: str, crosswalk: dict) -> str | None:
    """Resolve one pick for a run of mechanism ``mech``.

    A crosswalk concept resolves to that mechanism's species (``None``
    when the concept has no row for ``mech``); anything else is a raw
    species name and passes through verbatim.
    """
    if pick in crosswalk:
        return crosswalk[pick].get(mech)
    return pick


@dataclass
class SeriesSpec:
    """One plottable line — values already unit-converted."""

    run_id: str
    species: str
    #: what the legend shows: ``"<run_id>: <species>"``
    label: str
    t_s: np.ndarray
    values: np.ndarray


def export_csv(series: list[SeriesSpec], unit: str) -> str:
    """Long-format CSV *text*: ``run,species,t_s,<unit>``.

    Each series contributes its own rows on its own native time grid —
    mixed grids are concatenated, never reconciled.  Returns a string;
    writes nothing.
    """
    header = f"run,species,t_s,{unit}"
    if not series:
        return header + "\n"
    frames = [
        pd.DataFrame(
            {
                "run": s.run_id,
                "species": s.species,
                "t_s": s.t_s,
                unit: s.values,
            }
        )
        for s in series
    ]
    return pd.concat(frames, ignore_index=True).to_csv(index=False)


# ------------------------------------------------- session helpers (private)


def _crosswalk() -> dict[str, dict[str, str]]:
    """The real crosswalk, loaded once per session."""
    global _CROSSWALK
    if _CROSSWALK is None:
        from webapp.scenario import load_crosswalk

        _CROSSWALK = load_crosswalk()
    return _CROSSWALK


def _resolve_pick(pick: str, columns, crosswalk: dict) -> str | None:
    """Resolve a pick against one run's actual CSV columns.

    Raw name present -> verbatim; else, for a crosswalk concept, the first
    of the concept's per-mechanism species that exists in ``columns`` (the
    run's species naming identifies its mechanism); else ``None``.
    """
    if pick in columns:
        return pick
    if pick in crosswalk:
        for species in crosswalk[pick].values():
            if species in columns:
                return species
    return None


def _series_style(key: tuple[str, str]) -> tuple[str, str]:
    """``(color, line_dash)`` for a series identity, in fixed palette order.

    The first time a key is seen it takes the next free slot and keeps it
    for the whole session — the series count changing never repaints
    existing series.
    """
    if key not in _SERIES_SLOT:
        _SERIES_SLOT[key] = len(_SERIES_SLOT)
    slot = _SERIES_SLOT[key]
    color = SERIES_COLORS[slot % len(SERIES_COLORS)]
    dash = SERIES_DASHES[(slot // len(SERIES_COLORS)) % len(SERIES_DASHES)]
    return color, dash


def _ensure_bokeh_extension() -> None:
    """Load the Bokeh plotting extension once (cheap no-op afterwards)."""
    global _BOKEH_EXTENSION_LOADED
    if not _BOKEH_EXTENSION_LOADED:
        hv.extension("bokeh")
        _BOKEH_EXTENSION_LOADED = True


# ------------------------------------------------------------------- card


class VisualizationCard(param.Parameterized):
    """One visualization card: the query ``run_ids x picks`` -> lines.

    Pure session state — the card holds parameters only and renders
    on demand via :meth:`panel`; it writes nothing to disk.
    """

    run_ids = param.List(default=[], doc="Run ids to plot.")
    picks = param.List(
        default=[], doc="Species or concept names; resolved per run."
    )
    unit = param.Selector(
        default="ppb", objects=list(UNITS), doc="Display unit."
    )
    log_y = param.Boolean(
        default=True,
        doc="Logarithmic y axis (toggle for the linear companion view).",
    )
    view = param.Selector(
        default="overlay",
        objects=["overlay", "small"],
        doc="Overlay all series, or one mini panel per series.",
    )
    data_fn = param.Callable(
        doc="run_id -> run DataFrame (t_s,SPECIES in mol/m³)."
    )
    c_air_fn = param.Callable(
        default=None,
        allow_None=True,
        doc="run_id -> mol/m³ of air for the ppb conversion (the run's own"
        " temperature); None keeps the fixed 298.15 K constant (40.875).",
    )

    #: curve geometry per view — thin 2 px lines, wide overlay, small panes
    _GEOMETRY = {"overlay": (760, 360), "small": (340, 240)}

    def panel(self) -> Viewable:
        """Render the card's current query as a Panel viewable."""
        _ensure_bokeh_extension()
        specs = self._series()
        if not specs:
            return pn.pane.Markdown(
                "*No plottable series — pick runs and species/concepts.*"
            )
        width, height = self._GEOMETRY.get(self.view, self._GEOMETRY["overlay"])
        ylabel = UNIT_LABELS.get(self.unit, self.unit)
        curves = {}
        for spec in specs:
            color, dash = _series_style((spec.run_id, spec.species))
            curve = hv.Curve(
                (spec.t_s, spec.values),
                kdims=["t_s"],
                vdims=[self.unit],
                label=spec.label,
            )
            curve = curve.opts(
                color=color,
                line_dash=dash,
                line_width=2,
                tools=["hover"],
                logy=self.log_y,
                width=width,
                height=height,
                xlabel="time (s)",
                ylabel=ylabel,
            )
            curves[spec.label] = curve
        if self.view == "small":
            obj = hv.NdLayout(curves, kdims=["Series"])
        else:
            obj = hv.Overlay(list(curves.values()))
        return pn.pane.HoloViews(obj)

    # ---------------------------------------------------------- internals

    def _series(self) -> list[SeriesSpec]:
        """Resolve the query into plottable SeriesSpecs (native grids)."""
        crosswalk = _crosswalk()
        specs: list[SeriesSpec] = []
        seen: set[tuple[str, str]] = set()
        for run_id in self.run_ids:
            try:
                df = self.data_fn(run_id)
            except Exception:  # run not finished / CSV unreadable: skip it
                continue
            columns = list(df.columns)
            # ppb converts at THIS run's air concentration when a resolver
            # is wired (per-run temperature, not one fixed 298.15 K)
            c_air = (
                self.c_air_fn(run_id)
                if self.unit == "ppb" and self.c_air_fn is not None
                else 40.875
            )
            for pick in self.picks:
                species = _resolve_pick(pick, columns, crosswalk)
                if species is None or species == "t_s":
                    continue
                if (run_id, species) in seen:  # two picks, same species
                    continue
                seen.add((run_id, species))
                specs.append(
                    SeriesSpec(
                        run_id=run_id,
                        species=species,
                        label=f"{run_id}: {species}",
                        t_s=df["t_s"].to_numpy(dtype=float),
                        values=convert(
                            df[species].to_numpy(dtype=float), self.unit, c_air=c_air
                        ),
                    )
                )
        return specs
