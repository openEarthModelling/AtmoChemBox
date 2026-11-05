"""MechBox Explorer — the single-page Panel app (composition root, Task 8).

``build_app(runmgr)`` assembles the approved mockup
(``docs/superpowers/specs/2026-10-29-mechbox-ui-mockup.html``) into a
:class:`panel.template.FastListTemplate`:

- **Top bar** — health chip (workers busy, lowered-system cache GiB read
  from :meth:`RunManager.cache_info` — real worker events, never invented)
  next to the theme toggle: the Fast template's NATIVE header switch, which
  reloads the session with ``?theme=default`` and rebuilds it light — dark
  is the default, and the visualization palette
  (``vizcards.SERIES_COLORS``) follows the same session argument.
- **Scenario sidebar** (collapsible via the template's native toggle) —
  family-grouped mechanism multi-select with search, days / temperature /
  photolysis mode / J scale / solver, the X_INIT concept table (ppb) plus
  raw per-mechanism overrides and the pre-launch ``preflight_warnings``
  banner, and the Launch button labeled with the batch size.
- **Main** — visualization cards (:class:`webapp.vizcards.VisualizationCard`
  framed with pickers/toggles/export), added and removed freely.
- **Runs drawer** (collapsible bottom card) — status dot, progress %, and
  cancel / clone-config / send-to-card per run.

This module is layout + watchers ONLY: every computation lives in the
consumed modules (``runmgr``, ``scenario``, ``vizcards``).  UI text is
English (spec); the free-text card titles accept any script (Chinese
included) — nothing filters them.

Periodic callbacks: ``runmgr.poll`` is registered exactly once at
``POLL_SECONDS`` cadence (the mandated drive loop).  A second registration
of the controller's ``tick`` refreshes the chip and drawer at the same
cadence — ``RunManager.progress`` / ``cache_info()`` are deliberately not
param events, so a runs-watcher alone would freeze the progress column
between status transitions.  Without a running event loop (plain import /
pytest) the registrar is called with ``start=False`` — observable, never
scheduled.

Module-level ``app`` wires a real :class:`RunManager` over
``config.RUNS_DIR`` (constructing it triggers orphan recovery) so that
``panel serve webapp/app.py --show`` serves the app directly.
"""

from __future__ import annotations

import asyncio
import json
from dataclasses import dataclass
from datetime import datetime
from io import StringIO
from pathlib import Path

import panel as pn

from webapp import config, vizcards
from webapp.runmgr import RunManager
from webapp.scenario import PHOTOLYSIS_MODES, SOLVERS, Scenario, load_crosswalk
from webapp.vizcards import (
    UNITS,
    VisualizationCard,
    export_csv,
    picker_species,
    read_run_csv,
)

pn.extension()


def _session_theme() -> str:
    """The session's theme: Panel's ``?theme=`` URL arg, dark by default.

    The Fast template's native header switch reloads the page with
    ``?theme=dark`` / ``?theme=default``; each session's template (and the
    card palette) is derived from that argument, exactly like every
    Fast-template Panel app.
    """
    raw = pn.state.session_args.get("theme", [b""])[0].decode("utf-8", "ignore")
    return raw if raw in ("dark", "default") else "dark"

# ----------------------------------------------------------------- families

#: Family of ``*_tuvx`` mechanisms (TUV-x hosted photolysis).
FAMILY_TUVX = "TUV-x hosted"

#: Display order of the mechanism families (brief Step 3 prefix map, plus
#: the controller rulings: ``cbm4`` joins Carbon Bond; the ``*_tuvx``
#: suffix is matched before any mozart-family prefix).
FAMILY_ORDER = (
    FAMILY_TUVX,
    "Carbon Bond",
    "RACM / RADM2",
    "CRI",
    "MOZART",
    "SAPRC",
    "CBMZ",
    "Other WRF",
)

_FAMILY_PREFIXES: tuple[tuple[str, str], ...] = (
    ("cb05", "Carbon Bond"),
    ("cbm4", "Carbon Bond"),
    ("racm", "RACM / RADM2"),
    ("radm2", "RACM / RADM2"),
    ("gocartracm", "RACM / RADM2"),
    ("cri", "CRI"),
    ("mozart", "MOZART"),
    ("mozcart", "MOZART"),
    ("t1_", "MOZART"),
    ("saprc", "SAPRC"),
    ("cbmz", "CBMZ"),
    ("nmhc9", "Other WRF"),
)

#: Mockup's initial concept rows (ppb).
DEFAULT_CONCEPT_PPB: dict[str, float] = {
    "ISOP_PARENT": 2.0,
    "O3": 40.0,
    "NO": 0.5,
    "NO2": 2.0,
    "CO": 150.0,
}

#: Status dot colors (mockup palette).
STATUS_COLORS = {
    "done": "#0ca30c",
    "running": "#3987e5",
    "queued": "#898781",
    "failed": "#d03b3b",
    "cancelled": "#fab219",
}


def mech_family(name: str) -> str:
    """Family of one mechanism name — ``*_tuvx`` suffix wins over prefixes."""
    if name.endswith("_tuvx"):
        return FAMILY_TUVX
    for prefix, family in _FAMILY_PREFIXES:
        if name.startswith(prefix):
            return family
    return "Other WRF"


#: Mechanism YAMLs in ``MECH_DIR`` the app does NOT offer.  The gc-het-uptake
#: freeze (``geoschem_fullchem_het``, 2026-10-31) is a box-suite artifact for
#: ``julia_runner/drivers/het_box.jl``: lowering it needs the het handler layer
#: (``geos_chem_het_handlers``/``GEOS_Chem_HetUptake``) the webapp worker does not load
#: yet — the app lists exactly what the worker can lower.
#: ``mcm_isoprene_converted_v2`` (2026-11-01) is the mcm chain's conversion
#: intermediate — an input to ``scripts/mcm_tuvx_photolysis.py``, not a
#: box mechanism the worker offers.  The 14.8.0 het freeze
#: (``geoschem_fullchem_het_1480``) is a paper artifact of the 14.8.0
#: upgrade, hidden for the same scenario reason as the 14.5.0 het twin.
#: (``geoschem_fullchem_tuvx_1480`` was unhidden 2026-11-05 once the
#: crosswalk/X_INIT defaults covered the mechanism — its 6 new multiphase
#: species LHMSAQ/LHMSMP/MDL/PHMSAQ/PHMSMP/PSO4MP start implicit-0 as
#: products.)  ``geoschem_carbon`` (2026-11-02)
#: is frozen but its 6 ``geoschem-host-rate`` slot rows have no Julia
#: runtime handler yet (ChemMechSim can't lower them) — unhide when the
#: handler lands.  ``geoschem_hg`` (2026-11-02) likewise: its 35
#: ``gc-het-hg`` rows and 23 host-J photolysis placeholders have no Julia
#: runtime handlers yet.  ``geoschem_fullchem_het_1480_unstripped``
#: (2026-11-04, fix ④) is the ``--keep-educts`` freeze variant: a
#: Julia-only dialect (61 ``state-second-order`` keeper rows, the sea-salt
#: reservoirs as state reactants) driven by het_box.jl's deplete
#: experiment — not Cantera-loadable and not webapp-official.
WEBAPP_HIDDEN_MECHS = ("geoschem_fullchem_het", "mcm_isoprene_converted_v2",
                       "geoschem_fullchem_het_1480",
                       "geoschem_fullchem_het_1480_unstripped",
                       "geoschem_carbon",
                       "geoschem_hg")

#: Why each hidden mechanism is hidden (2026-11-05, plan Task 3) — one line
#: per entry, keyed exactly by ``WEBAPP_HIDDEN_MECHS`` (pinned by
#: tests/test_webapp_coverage.py).  A name here without a reason is a name
#: nobody will remember how to unhide.
WEBAPP_HIDDEN_REASONS = {
    "geoschem_fullchem_het":
        "het scenario freeze (14.5.0) — comparison baseline for the "
        "1480-vs-1450 / het-vs-gas / family-ledger figures; the worker "
        "cannot drive het scenarios",
    "mcm_isoprene_converted_v2":
        "conversion INTERMEDIATE of the MCM chain — the tuvx twin is the "
        "entry point, this is an input to scripts/mcm_tuvx_photolysis.py",
    "geoschem_fullchem_het_1480":
        "het scenario freeze (14.8.0) — same comparison-baseline role and "
        "worker limitation as the 14.5.0 het twin",
    "geoschem_fullchem_het_1480_unstripped":
        "fix-4 --keep-educts keeper dialect (61 state-second-order rows, "
        "sea-salt reservoirs as state reactants) — Julia-only, driven by "
        "het_box.jl's deplete experiment, not Cantera-loadable",
    "geoschem_carbon":
        "converter-completeness artifact — its 6 geoschem-host-rate slot "
        "rows have no Julia handler (handlers not scheduled; unhide if "
        "that ever lands)",
    "geoschem_hg":
        "converter-completeness artifact — 35 gc-het-hg rows + 23 host-J "
        "photolysis placeholders have no Julia handlers (not scheduled)",
}


def list_mechanisms(mech_dir=config.MECH_DIR) -> list[str]:
    """Converted mechanism names offered in the app (``*.yaml`` stems)."""
    return sorted(path.stem for path in Path(mech_dir).rglob("*.yaml")
                  if path.stem not in WEBAPP_HIDDEN_MECHS)


def group_by_family(names) -> dict[str, list[str]]:
    """Group mechanism names into ``{family: [mech, ...]}`` (no drops)."""
    groups: dict[str, list[str]] = {family: [] for family in FAMILY_ORDER}
    for name in sorted(names):
        groups[mech_family(name)].append(name)
    return groups


# ------------------------------------------------------------------ helpers


def _fmt_elapsed(rec) -> str:
    """``MM:SS`` / ``H:MM:SS`` between ``started_at`` and finish (or now)."""
    if not rec.started_at:
        return "—"
    try:
        t0 = datetime.fromisoformat(rec.started_at)
        t1 = datetime.fromisoformat(rec.finished_at or datetime.now().isoformat(timespec="seconds"))
    except ValueError:
        return "—"
    secs = max(0, int((t1 - t0).total_seconds()))
    hours, rem = divmod(secs, 3600)
    minutes, seconds = divmod(rem, 60)
    return f"{hours}:{minutes:02d}:{seconds:02d}" if hours else f"{minutes:02d}:{seconds:02d}"


def _read_run_config(runmgr, rec) -> dict | None:
    """A run's persisted ``config.json`` payload, ``None`` when unreadable."""
    try:
        return json.loads(
            (Path(runmgr.runs_dir) / rec.config_relpath).read_text(encoding="utf-8")
        )
    except (OSError, ValueError):
        return None


def _run_temperature_k(runmgr, run_id) -> float | None:
    """A run's persisted ``temperature_k``, ``None`` when unresolvable
    (unknown run, missing/unreadable config, key absent)."""
    rec = next((r for r in runmgr.runs if r.run_id == run_id), None)
    if rec is None:
        return None
    payload = _read_run_config(runmgr, rec)
    if payload is None:
        return None
    try:
        return float(payload["scenario"]["temperature_k"])
    except (KeyError, TypeError, ValueError):
        return None


def _fmt_summary(runmgr, rec) -> str:
    """``4 d · 298 K · diurnal · J×1`` from the run's persisted config."""
    payload = _read_run_config(runmgr, rec)
    if payload is None:
        return ""
    try:
        scenario = payload["scenario"]
        return (
            f"{scenario['days']:g} d · {scenario['temperature_k']:g} K"
            f" · {scenario['photolysis_mode']} · J×{scenario['j_scale']:g}"
        )
    except (KeyError, TypeError, ValueError):
        return ""


def _widget_float(value, fallback: float) -> float:
    """Widget value as float, ``fallback`` for a cleared (``None``) input.

    The fallbacks callers pass are out-of-bounds on purpose, so
    :meth:`Scenario.validate` reports them in the flash/preflight message
    instead of ``float(None)`` killing the launch callback before any
    message reaches the user.
    """
    return float(value) if value is not None else fallback


# -------------------------------------------------------------- card frames


class _CardUI:
    """UI frame around one :class:`VisualizationCard` (title, pickers,
    toggles, CSV export).  Session state only — nothing persists."""

    def __init__(self, app: "_App", index: int):
        self.app = app
        self.card = VisualizationCard(data_fn=app.data_fn, c_air_fn=app.c_air_fn)
        self.title = pn.widgets.TextInput(name="Title", value=f"Card {index}", width=170)
        self.runs_pick = pn.widgets.MultiChoice(
            name="Runs",
            options=app.run_options(),
            value=[],
            sizing_mode="stretch_width",
        )
        self.runs_pick.param.watch(self._on_runs, "value")
        self.picks_pick = pn.widgets.MultiChoice(
            name="Species / concepts",
            options=app.pick_options(self.card.run_ids),
            value=[],
            sizing_mode="stretch_width",
        )
        self.picks_pick.param.watch(self._on_picks, "value")
        self.unit_sel = pn.widgets.Select(name="Unit", options=list(UNITS), value="ppb", width=100)
        self.unit_sel.param.watch(self._on_unit, "value")
        self.log_sel = pn.widgets.RadioButtonGroup(options=["log", "linear"], value="log", width=130)
        self.log_sel.param.watch(self._on_log, "value")
        self.view_sel = pn.widgets.RadioButtonGroup(options=["overlay", "small"], value="overlay", width=170)
        self.view_sel.param.watch(self._on_view, "value")
        self.download = pn.widgets.FileDownload(
            filename="mechbox_series.csv",
            callback=self._export,
            button_type="default",
        )
        self.remove_btn = pn.widgets.Button(name="✕ remove", width=90)
        self.remove_btn.on_click(lambda event: self.app.remove_card(self))
        self.plot_holder = pn.Column(sizing_mode="stretch_width")
        self.frame = pn.Card(
            pn.Row(
                self.title,
                self.runs_pick,
                self.picks_pick,
                self.unit_sel,
                self.log_sel,
                self.view_sel,
                self.download,
                self.remove_btn,
                sizing_mode="stretch_width",
            ),
            self.plot_holder,
            title=f"Card {index}",
            collapsible=False,
            sizing_mode="stretch_width",
        )
        self.render()

    # ------------------------------------------------------ widget watchers

    def _on_runs(self, event):
        self.set_runs(event.new)

    def _on_picks(self, event):
        self.card.picks = list(event.new)
        self.picks_pick.options = self.app.pick_options(self.card.run_ids)
        self.render()

    def _on_unit(self, event):
        self.card.unit = event.new
        self.render()

    def _on_log(self, event):
        self.card.log_y = event.new == "log"
        self.render()

    def _on_view(self, event):
        self.card.view = event.new
        self.render()

    # ------------------------------------------------------------- actions

    def set_runs(self, run_ids) -> None:
        """Set the card's run query (dedup, order preserved) and re-render."""
        seen: list[str] = []
        for run_id in run_ids:
            if run_id not in seen:
                seen.append(run_id)
        self.card.run_ids = seen
        if self.runs_pick.value != seen:
            self.runs_pick.value = seen  # watcher re-enters set_runs — a no-op
        self.picks_pick.options = self.app.pick_options(seen)
        self.render()

    def render(self) -> None:
        self.plot_holder.objects = [self.card.panel()]

    def _export(self) -> StringIO:
        """CSV of the card's currently plotted series (long format)."""
        return StringIO(export_csv(self.card._series(), self.card.unit))


@dataclass
class _DrawerRow:
    """Per-run widgets of the runs drawer (test/debug access points)."""

    status_pane: pn.pane.HTML
    progress_pane: pn.pane.Markdown
    summary_pane: pn.pane.Markdown
    cancel_btn: pn.widgets.Button | None = None
    clone_btn: pn.widgets.Button | None = None
    to_card_btn: pn.widgets.Button | None = None


# ---------------------------------------------------------------- controller


class _App:
    """Widgets + watchers for one app instance (layout only, no logic)."""

    def __init__(self, runmgr):
        self.runmgr = runmgr
        self.template: pn.template.FastListTemplate | None = None
        self._dark = _session_theme() == "dark"
        # the light/dark variant of the validated series palette (Task 7)
        vizcards.SERIES_COLORS = (
            vizcards.SERIES_COLORS_DARK if self._dark else vizcards.SERIES_COLORS_LIGHT
        )
        self.cards: list[_CardUI] = []
        self._done_key: tuple | None = None

        self.mechs = list_mechanisms()
        self.families = group_by_family(self.mechs)
        self.concepts = sorted(load_crosswalk())

        self._selected: set[str] = set()
        self._concept_ppb: dict[str, float] = dict(DEFAULT_CONCEPT_PPB)
        self._override_ppb: dict[tuple[str, str], float] = {}

        self._build_header()
        self._build_sidebar()
        self._build_main()

        self.runmgr.param.watch(self._on_runs_param, "runs")
        self.refresh_runs()
        self.refresh_health()

    # ================================================================ header

    def _build_header(self) -> None:
        # the theme toggle is the Fast template's NATIVE header switch
        # (theme_toggle=True): it reloads the session with ?theme=… and the
        # template + card palette are rebuilt from that arg per session.
        self.health_chip = pn.pane.HTML("")

    def refresh_health(self) -> None:
        """Rebuild the chip: busy workers + lowered-cache GiB (real data)."""
        runs = list(self.runmgr.runs)
        busy = sum(1 for rec in runs if rec.status == "running")
        pool = getattr(self.runmgr, "pool_size", config.POOL_SIZE)
        try:
            slots = self.runmgr.cache_info()
        except AttributeError:
            slots = []
        gib = sum(rss for slot in slots for rss in slot.values())
        # busiest worker's slot vs the per-worker cap — same scope.  (The
        # pool-wide sum would need pool*LRU_CAP as its denominator; pairing
        # it with LRU_CAP alone would read as an invariant violation.)
        busiest = max((len(slot) for slot in slots), default=0)
        self.health_chip.object = (
            f'<span style="color:#0ca30c">●</span> workers {busy}/{pool} busy'
            f" · cache {gib:.1f} GiB · busiest worker {busiest}/{config.LRU_CAP} lowered"
        )

    # =============================================================== sidebar

    def _build_sidebar(self) -> None:
        # --- mechanisms: family-grouped checkboxes + search
        self.mech_count = pn.pane.Markdown("0 selected")
        self.search = pn.widgets.TextInput(
            placeholder="Search mechanism or family…", sizing_mode="stretch_width"
        )
        self.search.param.watch(self._on_search, "value")
        self.mech_area = pn.Column(*self._mech_panels(""))

        # --- conditions
        self.days = pn.widgets.FloatInput(name="Days", value=4.0, step=0.5)
        self.temp_k = pn.widgets.FloatInput(name="Temperature (K)", value=298.0, step=0.5)
        self.mode_sel = pn.widgets.RadioButtonGroup(
            name="Photolysis", options=list(PHOTOLYSIS_MODES), value="diurnal"
        )
        self.j_scale = pn.widgets.FloatSlider(
            name="J scale", start=0.0, end=3.0, step=0.1, value=1.0
        )
        self.solver_sel = pn.widgets.Select(name="Solver", options=list(SOLVERS))

        # --- X_INIT concepts (ppb) + raw overrides
        self.concept_sel = pn.widgets.MultiChoice(
            name="X_INIT concepts",
            options=self.concepts,
            value=[c for c in self.concepts if c in DEFAULT_CONCEPT_PPB],
            sizing_mode="stretch_width",
        )
        self.concept_sel.param.watch(self._on_concept_set, "value")
        self.concept_rows = pn.Column(*self._concept_row_widgets())

        self.ov_mech = pn.widgets.Select(name="Mechanism", options=self.mechs, width=170)
        self.ov_species = pn.widgets.TextInput(name="Species", placeholder="e.g. ISOP", width=150)
        self.ov_value = pn.widgets.FloatInput(name="ppb", value=1.0, width=90)
        self.ov_add = pn.widgets.Button(name="Add override", width=110)
        self.ov_add.on_click(self._on_add_override)
        self.override_rows = pn.Column()

        self.preflight_pane = pn.pane.Markdown(
            "*Preflight: select mechanisms to check X_INIT mapping.*",
            sizing_mode="stretch_width",
        )
        self.flash_pane = pn.pane.Alert("", alert_type="info", sizing_mode="stretch_width")
        self.launch_btn = pn.widgets.Button(
            name="▶ Launch — select mechanisms", button_type="primary"
        )
        self.launch_btn.on_click(self._on_launch)

        self.sidebar = pn.Column(
            pn.pane.Markdown("### Mechanisms"),
            self.mech_count,
            self.search,
            self.mech_area,
            pn.layout.Divider(),
            pn.pane.Markdown("### Conditions"),
            self.days,
            self.temp_k,
            self.mode_sel,
            self.j_scale,
            self.solver_sel,
            pn.layout.Divider(),
            pn.pane.Markdown("### Initial conditions"),
            self.concept_sel,
            self.concept_rows,
            pn.pane.Markdown('<small>Raw overrides (per mechanism): *species*@*mech*, value in ppb</small>'),
            pn.Row(self.ov_mech, self.ov_species, self.ov_value, self.ov_add),
            self.override_rows,
            self.preflight_pane,
            self.flash_pane,
            self.launch_btn,
            sizing_mode="stretch_width",
        )
        self._after_selection_change()

    # ---- mechanism groups

    def _mech_panels(self, query: str) -> list:
        """Family header + checkbox group per family matching ``query``."""
        self._mech_groups: dict[str, pn.widgets.CheckBoxGroup] = {}
        q = query.strip().lower()
        panes: list = []
        for family in FAMILY_ORDER:
            names = [
                mech
                for mech in self.families[family]
                if not q or q in mech.lower() or q in family.lower()
            ]
            if not names:
                continue
            group = pn.widgets.CheckBoxGroup(
                options=names, value=[m for m in names if m in self._selected], inline=False
            )
            group.param.watch(
                lambda event, fam=family: self._on_group_change(fam, event.new), "value"
            )
            self._mech_groups[family] = group
            panes.append(pn.pane.Markdown(f"**{family}**", margin=(8, 0, 0, 0)))
            panes.append(group)
        if not panes:
            panes = [pn.pane.Markdown("*No mechanism matches the search.*")]
        return panes

    def _on_search(self, event=None) -> None:
        self.mech_area.objects = self._mech_panels(self.search.value)

    def _on_group_change(self, family: str, new_value: list) -> None:
        options = set(self._mech_groups[family].options)
        # hidden (filtered-out) groups keep their selections: only this
        # group's options are re-derived from its new value
        self._selected = (self._selected - options) | set(new_value)
        self._after_selection_change()

    def set_selected_mechs(self, names) -> None:
        """Programmatic selection (tests, clone flows): rebuild the groups."""
        known = set(self.mechs)
        self._selected = {name for name in names if name in known}
        self.mech_area.objects = self._mech_panels(self.search.value)
        self._after_selection_change()

    def selected_mechs(self) -> list[str]:
        return sorted(self._selected)

    def visible_mechs(self) -> list[str]:
        return sorted(
            mech for group in self._mech_groups.values() for mech in group.options
        )

    def _after_selection_change(self) -> None:
        total = len(self.mechs)
        n = len(self._selected)
        self.mech_count.object = f"**{n} / {total}** selected"
        self.launch_btn.name = (
            f"▶ Launch {n} run{'s' if n != 1 else ''}" if n else "▶ Launch — select mechanisms"
        )
        self._recompute_preflight()

    # ---- X_INIT concepts

    def _concept_row_widgets(self) -> list:
        panes: list = []
        for concept in self.concept_sel.value:
            value_in = pn.widgets.FloatInput(value=self._concept_ppb.get(concept, 0.0), width=90)
            value_in.param.watch(
                lambda event, c=concept: self._concept_ppb.__setitem__(c, float(event.new)),
                "value",
            )
            remove = pn.widgets.Button(name="✕", width=36)
            remove.on_click(lambda event, c=concept: self._remove_concept(c))
            panes.append(pn.Row(pn.pane.Markdown(f"`{concept}`"), value_in, remove))
        return panes or [pn.pane.Markdown("*No concept rows — add some above.*")]

    def _on_concept_set(self, event=None) -> None:
        self.concept_rows.objects = self._concept_row_widgets()
        self._recompute_preflight()

    def _remove_concept(self, concept: str) -> None:
        if concept in self.concept_sel.value:
            self.concept_sel.value = [c for c in self.concept_sel.value if c != concept]

    # ---- raw overrides

    def _on_add_override(self, event=None) -> None:
        species = self.ov_species.value.strip()
        if not species:
            self._flash("An override needs a species name.", "warning")
            return
        self._override_ppb[(self.ov_mech.value, species)] = float(self.ov_value.value)
        self.ov_species.value = ""
        self._rebuild_override_rows()
        self._recompute_preflight()

    def _remove_override(self, key: tuple[str, str]) -> None:
        self._override_ppb.pop(key, None)
        self._rebuild_override_rows()
        self._recompute_preflight()

    def _rebuild_override_rows(self) -> None:
        panes: list = []
        for (mech, species), ppb in self._override_ppb.items():
            value_in = pn.widgets.FloatInput(value=ppb, width=90)
            value_in.param.watch(
                lambda event, k=(mech, species): self._override_ppb.__setitem__(k, float(event.new)),
                "value",
            )
            remove = pn.widgets.Button(name="✕", width=36)
            remove.on_click(lambda event, k=(mech, species): self._remove_override(k))
            panes.append(pn.Row(pn.pane.Markdown(f"`{species}`@{mech}"), value_in, remove))
        self.override_rows.objects = panes

    # ---- preflight / scenario / launch

    def _recompute_preflight(self) -> None:
        mechs = self.selected_mechs()
        if not mechs:
            self.preflight_pane.object = "*Preflight: select mechanisms to check X_INIT mapping.*"
            return
        warnings = self.runmgr.preflight_warnings(self.scenario(), mechs)
        if warnings:
            body = "\n".join(f"- ⚠ {w}" for w in warnings)
            self.preflight_pane.object = (
                "**Preflight warnings** — unmapped rows are skipped per mechanism"
                f" (launch proceeds anyway):\n{body}"
            )
        else:
            self.preflight_pane.object = "*Preflight: no unmapped concepts.*"

    def scenario(self) -> Scenario:
        """The Scenario the sidebar currently describes (ppb → mole fraction)."""
        active = set(self.concept_sel.value)
        overrides: dict[str, dict[str, float]] = {}
        for (mech, species), ppb in self._override_ppb.items():
            overrides.setdefault(mech, {})[species] = ppb * 1e-9
        return Scenario(
            days=_widget_float(self.days.value, 0.0),
            temperature_k=_widget_float(self.temp_k.value, 0.0),
            photolysis_mode=self.mode_sel.value,
            j_scale=_widget_float(self.j_scale.value, -1.0),
            solver=self.solver_sel.value,
            xinit_concepts={
                concept: ppb * 1e-9
                for concept, ppb in self._concept_ppb.items()
                if concept in active
            },
            xinit_overrides=overrides,
        )

    def load_scenario(self, scenario: Scenario) -> None:
        """Load a (cloned) Scenario into the sidebar widgets."""
        self.days.value = float(scenario.days)
        self.temp_k.value = float(scenario.temperature_k)
        if scenario.photolysis_mode in self.mode_sel.options:
            self.mode_sel.value = scenario.photolysis_mode
        self.j_scale.value = min(max(float(scenario.j_scale), self.j_scale.start), self.j_scale.end)
        if scenario.solver in self.solver_sel.options:
            self.solver_sel.value = scenario.solver
        self._concept_ppb = {
            concept: value / 1e-9 for concept, value in scenario.xinit_concepts.items()
        }
        self.concept_sel.value = [
            concept for concept in self.concepts if concept in self._concept_ppb
        ]
        self._override_ppb = {
            (mech, species): value / 1e-9
            for mech, species_values in scenario.xinit_overrides.items()
            for species, value in species_values.items()
        }
        self._rebuild_override_rows()
        self._recompute_preflight()

    def _on_launch(self, event=None) -> None:
        mechs = self.selected_mechs()
        if not mechs:
            self._flash("Select at least one mechanism.", "warning")
            return
        scenario = self.scenario()
        errors = scenario.validate()
        if errors:
            self._flash("Scenario invalid: " + "; ".join(errors), "danger")
            return
        try:
            ids = self.runmgr.launch_batch(scenario, mechs)
        except Exception as exc:  # a launch failure must never kill the UI
            self._flash(f"Launch failed: {exc}", "danger")
            return
        self._flash(f"Launched {len(ids)} runs — {', '.join(mechs)}.", "success")

    def _flash(self, text: str, kind: str = "info") -> None:
        self.flash_pane.object = text
        self.flash_pane.alert_type = kind

    # ================================================================== main

    def _build_main(self) -> None:
        self.cards_col = pn.Column(sizing_mode="stretch_width")
        self.add_card_btn = pn.widgets.Button(name="＋ Add visualization card")
        self.add_card_btn.on_click(lambda event: self.add_card())
        self.main_area = pn.Column(
            self.cards_col, self.add_card_btn, sizing_mode="stretch_width"
        )
        self.drawer_body = pn.Column(sizing_mode="stretch_width")
        self.drawer_card = pn.Card(
            self.drawer_body,
            title="Runs",
            collapsible=True,
            collapsed=False,
            sizing_mode="stretch_width",
        )
        self.drawer_rows: dict[str, _DrawerRow] = {}
        self._refresh_cards_col()

    def _refresh_cards_col(self) -> None:
        if self.cards:
            self.cards_col.objects = [card.frame for card in self.cards]
        else:
            self.cards_col.objects = [
                pn.pane.Markdown(
                    "*No visualization cards — add one, or send a finished run"
                    " here from the runs drawer.*"
                )
            ]

    def add_card(self) -> _CardUI:
        card = _CardUI(self, len(self.cards) + 1)
        self.cards.append(card)
        self._refresh_cards_col()
        return card

    def remove_card(self, card: _CardUI) -> None:
        if card in self.cards:
            self.cards.remove(card)
            self._refresh_cards_col()

    def send_to_card(self, run_id: str) -> _CardUI:
        """Make ``run_id`` a series source of the newest card (new if none)."""
        card = self.cards[-1] if self.cards else self.add_card()
        card.set_runs(card.card.run_ids + [run_id])
        self._flash(f"Run {run_id} added to a card — pick species to plot.", "info")
        return card

    def data_fn(self, run_id: str):
        """run_id -> DataFrame, for VisualizationCard (raises when absent)."""
        for rec in self.runmgr.runs:
            if rec.run_id == run_id:
                return read_run_csv(Path(self.runmgr.runs_dir) / rec.csv_relpath)
        raise FileNotFoundError(f"no run {run_id!r}")

    def c_air_fn(self, run_id: str) -> float:
        """run_id -> mol/m³ of air (ideal gas at P0) at the run's own
        temperature, for the cards' ppb conversion; 298.15 K semantics when
        the run's config.json is missing, unreadable, or lacks the key."""
        temperature = _run_temperature_k(self.runmgr, run_id)
        return vizcards.c_air_at(temperature if temperature is not None else 298.15)

    def run_options(self) -> list[tuple[str, str]]:
        """Picker options: finished runs (label shows mechanism)."""
        return [
            (f"{rec.run_id} · {rec.mech}", rec.run_id)
            for rec in self.runmgr.runs
            if rec.status == "done"
        ]

    def pick_options(self, run_ids) -> list[str]:
        """Picker options for a card: crosswalk concepts + the selected
        runs' own species columns (carriers and ``t_s`` excluded)."""
        names = set(self.concepts)
        for run_id in run_ids:
            try:
                names.update(picker_species(self.data_fn(run_id)))
            except Exception:  # run not readable — concepts still pickable
                continue
        return sorted(names)

    def _refresh_card_options(self) -> None:
        """Refresh every card's picker options when the done-run set changes."""
        done = tuple(sorted(rec.run_id for rec in self.runmgr.runs if rec.status == "done"))
        if done == self._done_key:
            return
        self._done_key = done
        options = self.run_options()
        for card in self.cards:
            card.runs_pick.options = options
            card.picks_pick.options = self.pick_options(card.card.run_ids)

    # ========================================================== runs drawer

    def refresh_runs(self) -> None:
        """Rebuild the runs drawer (newest first) and card picker options."""
        runs = list(self.runmgr.runs)
        counts: dict[str, int] = {}
        for rec in runs:
            counts[rec.status] = counts.get(rec.status, 0) + 1
        summary = " · ".join(f"{status} {n}" for status, n in sorted(counts.items()))
        self.drawer_card.title = f"Runs — {len(runs)}" + (f" ({summary})" if summary else "")

        if not runs:
            self.drawer_rows = {}
            self.drawer_body.objects = [
                pn.pane.Markdown("*No runs yet — launch a batch from the sidebar.*")
            ]
            self._refresh_card_options()
            return

        rows: list = []
        row_map: dict[str, _DrawerRow] = {}
        for rec in reversed(runs):
            row = self._drawer_row(rec)
            row_map[rec.run_id] = row
            rows.append(
                pn.Row(
                    pn.pane.HTML(f"<code>{rec.run_id}</code>", width=130),
                    pn.pane.Markdown(rec.mech, width=170),
                    pn.Row(row.summary_pane, row.status_pane, row.progress_pane, width=430),
                    pn.pane.Markdown(f"`{_fmt_elapsed(rec)}`", width=90),
                    *[
                        btn
                        for btn in (row.cancel_btn, row.clone_btn, row.to_card_btn)
                        if btn is not None
                    ],
                    sizing_mode="stretch_width",
                )
            )
        self.drawer_rows = row_map
        self.drawer_body.objects = rows
        self._refresh_card_options()

    def _drawer_row(self, rec) -> _DrawerRow:
        color = STATUS_COLORS.get(rec.status, "#898781")
        status = f'<span style="color:{color}">●</span> {rec.status}'
        if rec.error:
            status += f" — {rec.error}"
        progress = getattr(self.runmgr, "progress", {})
        if rec.status == "running":
            fraction = progress.get(rec.run_id, 0.0)
            progress_pane = pn.pane.Markdown(f"**{int(round(fraction * 100))}%**", width=60)
        elif rec.status == "done":
            progress_pane = pn.pane.Markdown("✓", width=60)
        else:
            progress_pane = pn.pane.Markdown("—", width=60)

        row = _DrawerRow(
            status_pane=pn.pane.HTML(status, width=200),
            progress_pane=progress_pane,
            summary_pane=pn.pane.Markdown(_fmt_summary(self.runmgr, rec), width=160),
        )
        if rec.status in ("queued", "running"):
            row.cancel_btn = pn.widgets.Button(name="Cancel", width=80, button_type="danger")
            row.cancel_btn.on_click(
                lambda event, rid=rec.run_id: self._on_cancel(rid)
            )
        row.clone_btn = pn.widgets.Button(name="Clone config", width=105)
        row.clone_btn.on_click(lambda event, rid=rec.run_id: self.clone_config(rid))
        if rec.status == "done":
            row.to_card_btn = pn.widgets.Button(name="→ card", width=80)
            row.to_card_btn.on_click(lambda event, rid=rec.run_id: self.send_to_card(rid))
        return row

    def _on_cancel(self, run_id: str) -> None:
        if self.runmgr.cancel(run_id):
            self._flash(f"Cancelled {run_id}.", "warning")
        else:
            self._flash(f"{run_id} is no longer cancellable.", "info")

    def clone_config(self, run_id: str) -> Scenario | None:
        """Clone a run's launch Scenario into the sidebar (KeyError-safe)."""
        try:
            scenario = self.runmgr.clone_config(run_id)
        except KeyError:
            self._flash(f"Unknown run id {run_id} — cannot clone.", "warning")
            return None
        self.load_scenario(scenario)
        self._flash(f"Scenario cloned from {run_id} — review and launch.", "success")
        return scenario

    # ============================================================== polling

    def _on_runs_param(self, event=None) -> None:
        self.refresh_runs()
        self.refresh_health()

    def tick(self) -> None:
        """UI refresh at the poll cadence (``progress``/cache are not params)."""
        self.refresh_runs()
        self.refresh_health()


# ------------------------------------------------------------------ assembly


def build_app(runmgr) -> pn.template.FastListTemplate:
    """Assemble the single-page app around one RunManager (real or fake)."""
    controller = _App(runmgr)
    template = pn.template.FastListTemplate(
        title="⬢ MechBox Explorer",
        theme=_session_theme(),  # dark default; the native switch reloads ?theme=
        theme_toggle=True,
        accent_base_color="#3987e5",
        header=[controller.health_chip, pn.layout.HSpacer()],
        sidebar=[controller.sidebar],
        # a non-empty sidebar_footer makes the template render its native
        # ☰ sidebar-collapse toggle
        sidebar_footer=f"{len(controller.mechs)} mechanisms · ChemMechSim worker",
        collapsed_sidebar=False,
        sidebar_width=310,
        main=[controller.main_area, controller.drawer_card],
    )
    controller.template = template
    template.mechbox = controller  # handle for tests and debugging
    for callback in (runmgr.poll, controller.tick):
        _register_periodic(callback)
    return template


def _register_periodic(callback) -> None:
    """Register one periodic callback at the poll cadence.

    Under ``panel serve`` (a running event loop) this is exactly
    ``pn.state.add_periodic_callback(callback, POLL_SECONDS*1000)`` — the
    callback starts immediately.  Without a loop (plain import / pytest) the
    real registrar would raise after stranding an un-awaited coroutine, so
    the callback is registered with ``start=False``: a monkeypatched
    registrar still observes the call, and nothing is ever scheduled.
    """
    period = int(config.POLL_SECONDS * 1000)
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        pn.state.add_periodic_callback(callback, period, start=False)
    else:
        pn.state.add_periodic_callback(callback, period)


#: The served app: a real RunManager over ``webapp/runs`` (construction
#: triggers orphan recovery — interrupted runs are marked failed, finished
#: ones stay readable).
app = build_app(RunManager(config.RUNS_DIR))

app.servable()
