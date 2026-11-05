"""Tests for ``webapp.app`` — the single-page Panel app (Task 8).

``build_app(FakeRunMgr())`` assembles the whole UI against a fake with the
Task-4 RunManager surface (``launch_batch`` / ``poll`` / ``cancel`` /
``clone_config`` / ``preflight_warnings`` / ``runs`` param / ``progress``
dict / ``pool_size`` / ``runs_dir`` / the Task-8 ``cache_info`` accessor):
no Julia, no subprocess, no server.  Widgets are driven programmatically
(``value = ...``, ``clicks += 1``) — param watchers fire synchronously, so
assertions run against the freshly rebuilt panes.

The family map is validated against the REAL 32 webapp-visible mechanism
YAMLs in ``webapp.config.MECH_DIR`` (controller pre-flight ruling; the
gc-het-uptake freeze ``geoschem_fullchem_het`` is deliberately hidden —
``app.WEBAPP_HIDDEN_MECHS``, the worker cannot lower it yet), and the
``cache_info`` runmgr extension is driven through a real ``RunManager`` +
the fake-worker harness from ``test_runmgr``.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import panel as pn
import param
import pytest
from panel.theme import DarkTheme, DefaultTheme

from webapp import config, vizcards
from webapp.runmgr import RunRecord
from webapp.scenario import Scenario

# ----------------------------------------------------------------- fakes


class FakeRunMgr(param.Parameterized):
    """The RunManager surface the app consumes, scripted per test."""

    runs = param.List([])

    pool_size = 2

    def __init__(self, runs_dir, warnings=None, clone=None, cache=None):
        super().__init__()
        self.runs_dir = Path(runs_dir)
        self.progress: dict[str, float] = {}
        self.launched: list[tuple[object, list[str]]] = []
        self.cancelled: list[str] = []
        self.warning_text = list(warnings or [])
        #: Scenario returned by clone_config for known ids
        self.clone_result = clone or Scenario(days=2.5, j_scale=1.5)
        self._cache = list(cache or [])
        self.polls = 0

    def launch_batch(self, scenario, mechs):
        self.launched.append((scenario, list(mechs)))
        ids = [f"r2026-10-30.{i + 1:03d}" for i in range(len(mechs))]
        for run_id, mech in zip(ids, mechs):
            self.runs = self.runs + [
                RunRecord(
                    run_id=run_id,
                    mech=mech,
                    status="queued",
                    csv_relpath=f"{run_id}/box_states.csv",
                    config_relpath=f"{run_id}/config.json",
                )
            ]
        return ids

    def poll(self):
        self.polls += 1

    def cancel(self, run_id):
        self.cancelled.append(run_id)
        return True

    def clone_config(self, run_id):
        if not any(r.run_id == run_id for r in self.runs):
            raise KeyError(run_id)
        return self.clone_result

    def preflight_warnings(self, scenario, mechs):
        return list(self.warning_text)

    def cache_info(self):
        return [dict(entry) for entry in self._cache]


def write_run_csv(runs_dir, run_id, mech="cbm4") -> None:
    """A tiny readable run CSV + config.json under ``runs_dir``."""
    run_dir = Path(runs_dir) / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "box_states.csv").write_text(
        "t_s,O3,NO\n0.0,4.0875e-7,2.04e-8\n1800.0,4.0e-7,1.9e-8\n",
        encoding="utf-8",
    )
    (run_dir / "config.json").write_text(
        json.dumps(
            {"mech": mech, "scenario": Scenario(days=4.0).to_dict()}
        ),
        encoding="utf-8",
    )


@pytest.fixture()
def app(tmp_path):
    """A built app + its controller over a fake manager with three runs."""
    from webapp.app import build_app

    fake = FakeRunMgr(tmp_path / "runs")
    write_run_csv(fake.runs_dir, "r2026-10-30.002", "racm")
    now = "2026-10-30T12:00:00"
    fake.runs = [
        RunRecord(
            "r2026-10-30.001", "cbm4", "running",
            started_at=now, csv_relpath="r2026-10-30.001/box_states.csv",
            config_relpath="r2026-10-30.001/config.json",
        ),
        RunRecord(
            "r2026-10-30.002", "racm", "done",
            started_at=now, finished_at="2026-10-30T12:00:31",
            csv_relpath="r2026-10-30.002/box_states.csv",
            config_relpath="r2026-10-30.002/config.json",
        ),
        RunRecord(
            "r2026-10-30.003", "crimech", "failed", error="worker died",
            started_at=now, csv_relpath="r2026-10-30.003/box_states.csv",
            config_relpath="r2026-10-30.003/config.json",
        ),
    ]
    fake.progress = {"r2026-10-30.001": 0.63}
    fake._cache = [{"cbm4": 1.45}, {"racm": 1.31}]
    tmpl = build_app(fake)
    return tmpl, tmpl.mechbox, fake


# ------------------------------------------------------------ family map


def test_family_map_covers_every_mechanism_exactly_once():
    from webapp.app import FAMILY_ORDER, group_by_family, list_mechanisms, mech_family

    names = list_mechanisms()
    # tripwire: a new YAML must be grouped deliberately. 33 since 2026-11-05
    # (geoschem_fullchem_tuvx_1480 unhidden — crosswalk/X_INIT coverage landed).
    # (the `_fp` full-precision twin was retired 2026-11-05 — see
    # docs/superpowers/specs/2026-11-05-writer-fullprecision-refreeze-design.md)
    assert len(names) == 33
    assert all(mech_family(n) in FAMILY_ORDER for n in names)

    groups = group_by_family(names)
    flat = sorted(m for mechs in groups.values() for m in mechs)
    assert flat == sorted(names)  # every name lands in exactly one family

    # controller pre-flight rulings
    assert mech_family("cbm4") == "Carbon Bond"  # missing from the brief's map
    assert mech_family("geoschem_fullchem_tuvx") == "TUV-x hosted"  # suffix first
    assert mech_family("mcm_isoprene_tuvx") == "TUV-x hosted"
    assert mech_family("mozart") == "MOZART"  # prefix applies only w/o suffix
    assert mech_family("t1_mozcart") == "MOZART"
    assert mech_family("gocartracm") == "RACM / RADM2"
    assert mech_family("racmpm") == "RACM / RADM2"
    assert mech_family("nmhc9") == "Other WRF"


# ----------------------------------------------------------------- layout


def test_build_app_layout_sidebar_main_dark_default(app):
    import panel as pn

    tmpl, ctl, fake = app
    assert isinstance(tmpl, pn.template.FastListTemplate)
    assert len(tmpl.sidebar) > 0
    assert len(tmpl.main) > 0
    assert tmpl.theme is DarkTheme  # dark default per the approved mockup
    # the native collapse toggle renders only with a sidebar_footer (fast template)
    assert len(tmpl.sidebar_footer) > 0


def test_periodic_poll_registered_once(app, monkeypatch):
    import panel as pn

    tmpl, ctl, fake = app  # noqa: F841 — build first with the real registrar
    calls = []

    def recorder(cb, period=None, **kwargs):
        calls.append((cb, period))

    monkeypatch.setattr(pn.state, "add_periodic_callback", recorder)
    fake2 = FakeRunMgr(tmpl.mechbox.runmgr.runs_dir)
    from webapp.app import build_app

    build_app(fake2)
    poll_calls = [(cb, p) for cb, p in calls if cb == fake2.poll]
    assert len(poll_calls) == 1
    assert poll_calls[0][1] == config.POLL_SECONDS * 1000
    # every registration rides the poll cadence
    assert all(p == config.POLL_SECONDS * 1000 for _, p in calls)


def test_health_chip_reads_pool_and_cache_info(app):
    tmpl, ctl, fake = app
    ctl.refresh_health()
    chip = ctl.health_chip.object
    assert "1/2" in chip and "busy" in chip  # one running run of pool 2
    assert "2.8" in chip and "GiB" in chip  # 1.45 + 1.31, summed across slots
    assert "cache" in chip
    # lowered pair is same-scope: busiest worker's slot vs the per-worker cap
    # (the cap follows the sizing chain env > sizing.json > literal — pin it
    # dynamically, not to the {2, 8} fallback literal)
    assert f"1/{config.LRU_CAP} lowered" in chip


def test_health_chip_lowered_pair_is_same_scope(app):
    """Two fully cached workers must not render as an invariant violation.

    The pool-wide sum (2 x 8 = 16) must never be displayed against the
    per-worker cap: the rendered pair is per-slot (busiest worker) vs
    ``config.LRU_CAP``, so numerator <= denominator always holds.
    """
    tmpl, ctl, fake = app
    mechs = [f"m{i}" for i in range(config.LRU_CAP)]
    fake._cache = [dict.fromkeys(mechs, 1.0), dict.fromkeys(mechs, 1.0)]
    ctl.refresh_health()
    chip = ctl.health_chip.object
    match = re.search(r"(\d+)/(\d+) lowered", chip)
    assert match, chip
    numerator, denominator = int(match.group(1)), int(match.group(2))
    assert numerator <= denominator, chip  # can never read as N > cap
    assert numerator == config.LRU_CAP, chip  # busiest slot, not the pool sum (16)
    assert denominator == config.LRU_CAP, chip


def test_theme_dark_default_and_light_via_session_arg(app, monkeypatch):
    """The toggle is the Fast template's native switch: it reloads the
    session with ?theme=default — the template and the card palette are
    both derived from that session argument, dark by default."""
    from webapp.app import build_app

    tmpl, ctl, fake = app
    assert tmpl.theme is DarkTheme
    assert vizcards.SERIES_COLORS is vizcards.SERIES_COLORS_DARK

    monkeypatch.setattr(
        type(pn.state), "session_args", property(lambda self: {"theme": [b"default"]})
    )
    tmpl2 = build_app(FakeRunMgr(fake.runs_dir))
    assert tmpl2.theme is DefaultTheme
    assert vizcards.SERIES_COLORS is vizcards.SERIES_COLORS_LIGHT


# --------------------------------------------------------------- sidebar


def test_preflight_warnings_visible_in_sidebar_pane(tmp_path):
    from webapp.app import build_app

    warning = "cbm4: concept NO_SUCH_CONCEPT has no crosswalk mapping"
    fake = FakeRunMgr(tmp_path / "runs", warnings=[warning])
    tmpl = build_app(fake)
    ctl = tmpl.mechbox
    assert "no crosswalk mapping" not in ctl.preflight_pane.object  # nothing selected yet

    ctl.set_selected_mechs(["cbm4"])
    assert warning in ctl.preflight_pane.object


def test_launch_builds_scenario_and_labeled_batch(tmp_path):
    from webapp.app import build_app

    fake = FakeRunMgr(tmp_path / "runs")
    tmpl = build_app(fake)
    ctl = tmpl.mechbox

    assert "select" in ctl.launch_btn.name.lower()  # empty selection
    ctl.set_selected_mechs(["cbm4", "racm"])
    assert "Launch 2 runs" in ctl.launch_btn.name

    ctl.days.value = 2.0
    ctl.temp_k.value = 305.0
    ctl.mode_sel.value = "frozen"
    ctl.j_scale.value = 1.5
    ctl.solver_sel.value = "fbdf"

    ctl.launch_btn.clicks += 1

    assert len(fake.launched) == 1
    scenario, mechs = fake.launched[0]
    assert mechs == ["cbm4", "racm"]
    assert scenario.days == 2.0
    assert scenario.temperature_k == 305.0
    assert scenario.photolysis_mode == "frozen"
    assert scenario.j_scale == 1.5
    assert scenario.solver == "fbdf"
    # mockup's default concept rows, ppb -> mole fractions
    assert scenario.xinit_concepts["O3"] == pytest.approx(40e-9)
    assert scenario.xinit_concepts["NO"] == pytest.approx(0.5e-9)
    assert "Launched" in ctl.flash_pane.object


def test_launch_blocked_on_invalid_scenario_or_empty_selection(tmp_path):
    from webapp.app import build_app

    fake = FakeRunMgr(tmp_path / "runs")
    tmpl = build_app(fake)
    ctl = tmpl.mechbox

    ctl.launch_btn.clicks += 1  # no mechanism selected
    assert fake.launched == []
    assert "mechanism" in ctl.flash_pane.object.lower()

    ctl.set_selected_mechs(["cbm4"])
    ctl.days.value = 0.5  # Scenario.validate: days outside [1, 30]
    ctl.launch_btn.clicks += 1
    assert fake.launched == []
    assert "days" in ctl.flash_pane.object


def test_launch_with_cleared_days_widget_flashes_not_crashes(tmp_path):
    """A cleared FloatInput (value None) must reach Scenario.validate() —
    flash message, no exception — not die on float(None) in the callback."""
    from webapp.app import build_app

    fake = FakeRunMgr(tmp_path / "runs")
    ctl = build_app(fake).mechbox

    ctl.set_selected_mechs(["cbm4"])
    ctl.days.value = None  # cleared widget
    ctl.launch_btn.clicks += 1
    assert fake.launched == []
    assert "days" in ctl.flash_pane.object  # the range check rejected it


def test_mechanism_search_filters_family_groups(app):
    tmpl, ctl, fake = app
    ctl.set_selected_mechs(["cbm4", "racm"])
    assert sorted(ctl.selected_mechs()) == ["cbm4", "racm"]

    ctl.search.value = "carbon"
    visible = sorted(ctl.visible_mechs())
    assert "cbm4" in visible and "racm" not in visible
    # hidden selected mechanisms stay selected
    assert sorted(ctl.selected_mechs()) == ["cbm4", "racm"]

    ctl.search.value = ""
    assert len(ctl.visible_mechs()) == 33


# ----------------------------------------------------------------- cards


def test_add_remove_cards_and_free_text_title(app):
    tmpl, ctl, fake = app
    assert not ctl.cards
    assert "card" in _collect_text(ctl.main_area).lower()  # empty-state hint

    ctl.add_card_btn.clicks += 1
    ctl.add_card_btn.clicks += 1
    assert len(ctl.cards) == 2

    ctl.cards[0].title.value = "臭氧对比 card"  # free-text labels accept Chinese
    assert ctl.cards[0].title.value == "臭氧对比 card"

    ctl.cards[1].remove_btn.clicks += 1
    assert len(ctl.cards) == 1
    assert ctl.cards[0].title.value == "臭氧对比 card"  # survivor untouched


def test_send_to_card_adds_run_and_plots_series(app):
    tmpl, ctl, fake = app
    cui = ctl.send_to_card("r2026-10-30.002")  # the done run with a CSV
    assert ctl.cards == [cui]
    assert cui.card.run_ids == ["r2026-10-30.002"]
    cui.picks_pick.value = ["O3"]
    cui.render()
    import panel as pn

    assert any(isinstance(o, pn.pane.HoloViews) for o in cui.plot_holder)
    assert cui.card.picks == ["O3"]


def test_card_pickers_list_done_runs_and_pickable_species(app):
    tmpl, ctl, fake = app
    cui = ctl.add_card()
    run_values = [v for _, v in cui.runs_pick.options]
    assert "r2026-10-30.002" in run_values  # done runs are selectable sources
    assert "r2026-10-30.001" not in run_values  # still running — no CSV yet
    cui.runs_pick.value = ["r2026-10-30.002"]
    pick_values = list(cui.picks_pick.options)  # plain species/concept names
    assert "O3" in pick_values  # from the run's own CSV columns
    assert "ISOP_PARENT" in pick_values  # crosswalk concepts are pickable


def test_card_ppb_converts_at_each_runs_temperature(tmp_path):
    """The card-wired c_air_fn resolves each run's temperature_k from its
    persisted config.json (ideal gas at 101325 Pa), falling back to 298.15 K
    when the config is missing, unreadable, or temperature-less."""
    from webapp.app import build_app

    def _c_air(t):
        return 101325.0 / (8.314462618 * t)

    fake = FakeRunMgr(tmp_path / "runs")
    # run 001: a persisted config carrying a distinctive 310 K
    write_run_csv(fake.runs_dir, "r2026-10-30.001", "cbm4")
    cfg = Path(fake.runs_dir) / "r2026-10-30.001" / "config.json"
    payload = json.loads(cfg.read_text(encoding="utf-8"))
    payload["scenario"]["temperature_k"] = 310.0
    cfg.write_text(json.dumps(payload), encoding="utf-8")
    # run 002: a config whose scenario lacks temperature_k entirely
    run_dir = Path(fake.runs_dir) / "r2026-10-30.002"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "config.json").write_text(json.dumps({"mech": "racm", "scenario": {}}))
    fake.runs = [
        RunRecord(
            "r2026-10-30.001", "cbm4", "done",
            csv_relpath="r2026-10-30.001/box_states.csv",
            config_relpath="r2026-10-30.001/config.json",
        ),
        RunRecord(
            "r2026-10-30.002", "racm", "done",
            csv_relpath="r2026-10-30.002/box_states.csv",
            config_relpath="r2026-10-30.002/config.json",
        ),
    ]
    ctl = build_app(fake).mechbox

    assert ctl.c_air_fn("r2026-10-30.001") == pytest.approx(_c_air(310.0))
    # temperature-less config, config-less run (003), unknown run -> 298.15 K
    assert ctl.c_air_fn("r2026-10-30.002") == pytest.approx(_c_air(298.15))
    fake.runs = fake.runs + [
        RunRecord("r2026-10-30.003", "crimech", "done",
                  config_relpath="r2026-10-30.003/config.json")
    ]
    assert ctl.c_air_fn("r2026-10-30.003") == pytest.approx(_c_air(298.15))
    assert ctl.c_air_fn("r1999-01-01.999") == pytest.approx(_c_air(298.15))

    # the wiring reaches the cards the app builds (bound methods compare
    # by func + instance, not identity)
    cui = ctl.add_card()
    assert cui.card.c_air_fn == ctl.c_air_fn


# ------------------------------------------------------------- runs drawer


def test_runs_drawer_status_progress_and_actions(app):
    tmpl, ctl, fake = app
    rows = ctl.drawer_rows
    assert set(rows) == {"r2026-10-30.001", "r2026-10-30.002", "r2026-10-30.003"}

    assert "running" in rows["r2026-10-30.001"].status_pane.object
    assert "63%" in rows["r2026-10-30.001"].progress_pane.object  # progress dict
    assert "done" in rows["r2026-10-30.002"].status_pane.object
    assert "failed" in rows["r2026-10-30.003"].status_pane.object
    assert "worker died" in rows["r2026-10-30.003"].status_pane.object

    # scenario summary from the run's persisted config.json
    assert "4 d" in rows["r2026-10-30.002"].summary_pane.object

    # cancel acts on the manager
    rows["r2026-10-30.001"].cancel_btn.clicks += 1
    assert fake.cancelled == ["r2026-10-30.001"]

    # send-to-card wires the run into a (new) card
    rows["r2026-10-30.002"].to_card_btn.clicks += 1
    assert ctl.cards[0].card.run_ids == ["r2026-10-30.002"]


def test_clone_config_loads_scenario_and_catches_unknown_id(app):
    tmpl, ctl, fake = app
    assert ctl.days.value == 4.0
    ctl.clone_config("r2026-10-30.002")
    assert ctl.days.value == 2.5  # fake's canned clone loaded into the widgets
    assert ctl.j_scale.value == 1.5
    assert "clone" in ctl.flash_pane.object.lower() or "loaded" in ctl.flash_pane.object.lower()

    # unknown id: KeyError from the manager must not escape the UI
    ctl.clone_config("r1999-01-01.999")
    assert "unknown" in ctl.flash_pane.object.lower()


def test_empty_states_no_runs_no_cards(tmp_path):
    from webapp.app import build_app

    fake = FakeRunMgr(tmp_path / "runs")
    tmpl = build_app(fake)
    ctl = tmpl.mechbox
    assert ctl.drawer_rows == {}
    assert "no runs" in _collect_text(ctl.drawer_body).lower()
    ctl.refresh_health()  # zero workers busy, empty cache — no crash
    assert "0/2" in ctl.health_chip.object


# --------------------------------------------------- runmgr cache_info ext


def _lowering_worker(rss_map):
    """Fake-worker behavior: lowered(mech,rss) then done, per command."""
    from test_runmgr import FakeWorker
    from webapp.worker.protocol import Event

    def behavior(worker: FakeWorker, cmd):
        Path(cmd["csv_out"]).write_text("t_s,O3\n0.0,0.04\n", encoding="utf-8")
        worker.emit(
            Event(
                "lowered",
                {
                    "mech": cmd["mech"],
                    "seconds": 0.2,
                    "rss_gib": rss_map.get(cmd["mech"], 1.0),
                    "cached": False,
                },
            )
        )
        worker.emit(Event("done", {"run_id": cmd["run_id"], "rows": 2, "seconds": 0.1}))

    return behavior


def test_cache_info_mirrors_lowered_events_and_lru_eviction(tmp_path):
    from test_runmgr import Factory, FakeWorker, poll_until
    from webapp.runmgr import RunManager

    # enough names for the sizing chain's largest cap (fallback literal 8)
    all_mechs = [
        "cbm4", "racm", "crimech", "cbmz_bb", "saprc99", "mozart",
        "radm2", "racmsorg", "cb05_sorg_aq",
    ]
    rss = {m: 1.0 + 0.1 * i for i, m in enumerate(all_mechs)}
    mechs = all_mechs[: config.LRU_CAP + 1]  # cap+1 lowered -> oldest evicted
    factory = Factory(lambda: FakeWorker(default_behavior=_lowering_worker(rss)))
    mgr = RunManager(tmp_path, factory, pool_size=1)
    mgr.launch_batch(Scenario(), mechs)
    poll_until(mgr, lambda: all(r.status == "done" for r in mgr.runs))

    info = mgr.cache_info()
    assert len(info) == 1  # one pool slot
    slot = info[0]
    assert slot == {m: rss[m] for m in mechs[1:]}  # newest cap kept
    assert mechs[0] not in slot and mechs[-1] in slot


def test_cache_info_keeps_peak_and_refreshes_recency_on_hit(tmp_path):
    from test_runmgr import Factory, FakeWorker, poll_until
    from webapp.runmgr import RunManager
    from webapp.worker.protocol import Event

    def behavior(worker, cmd):
        Path(cmd["csv_out"]).write_text("t_s,O3\n0.0,0.04\n", encoding="utf-8")
        # the second visit to cbm4 is a cache hit reporting a smaller rss
        hit = cmd["mech"] == "cbm4" and len(worker.sent) > 1
        worker.emit(
            Event(
                "lowered",
                {
                    "mech": cmd["mech"],
                    "seconds": 0.0,
                    "rss_gib": 0.01 if hit else 1.4,
                    "cached": hit,
                },
            )
        )
        worker.emit(Event("done", {"run_id": cmd["run_id"], "rows": 2, "seconds": 0.1}))

    factory = Factory(lambda: FakeWorker(default_behavior=behavior))
    mgr = RunManager(tmp_path, factory, pool_size=1)
    # touch order: cbm4, racm, cbm4(HIT — recency refreshed), then enough
    # fresh mechanisms to exceed the cap -> racm (oldest-touched) evicted
    fresh = ["crimech", "cbmz_bb", "saprc99", "mozart", "radm2", "racmsorg",
             "cb05_sorg_aq"]
    seq = ["cbm4", "racm", "cbm4"] + fresh[: config.LRU_CAP - 1]
    mgr.launch_batch(Scenario(), seq)
    poll_until(mgr, lambda: all(r.status == "done" for r in mgr.runs))

    slot = mgr.cache_info()[0]
    assert slot["cbm4"] == 1.4  # peak kept despite the smaller re-report
    assert "racm" not in slot  # the hit refreshed cbm4; racm stayed stale
    assert len(slot) == config.LRU_CAP  # cbm4 + the mechs lowered after the hit


def test_cache_info_cleared_when_slot_worker_is_replaced(tmp_path):
    from test_runmgr import Factory, FakeWorker
    from webapp.runmgr import RunManager

    factory = Factory(lambda: FakeWorker(default_behavior=_lowering_worker({"cbm4": 1.2})))
    mgr = RunManager(tmp_path, factory, pool_size=1)
    mgr.launch_batch(Scenario(), ["cbm4"])
    for _ in range(10):
        mgr.poll()
    assert mgr.runs[0].status == "done"
    assert mgr.cache_info() == [{"cbm4": 1.2}]

    # a worker that dies mid-run is respawned: the fresh worker's LRU is empty
    from test_runmgr import die_mid_run

    factory.workers[0].default_behavior = die_mid_run
    mgr.launch_batch(Scenario(), ["racm"])
    mgr.poll()
    assert mgr.runs[-1].status == "failed"
    assert mgr.cache_info() == [{}]  # mirror reset with the replacement worker


# ------------------------------------------------------------- packaging


def test_requirements_pin_the_webapp_stack():
    text = (config.REPO_ROOT / "requirements.txt").read_text(encoding="utf-8")
    for pin in ("panel>=1.8", "holoviews>=1.19", "bokeh>=3.4"):
        assert pin in text

    import bokeh
    import holoviews
    import panel

    def vtuple(v):
        parts = v.split(".")[:2]
        return tuple(int(p) for p in parts)

    assert vtuple(panel.__version__) >= (1, 8)
    assert vtuple(holoviews.__version__) >= (1, 19)
    assert vtuple(bokeh.__version__) >= (3, 4)


def test_pytest_ini_excludes_slow_from_default_loop():
    text = (config.REPO_ROOT / "pytest.ini").read_text(encoding="utf-8")
    assert "slow" in text
    assert 'addopts = -m "not slow"' in text


def test_gitignore_excludes_webapp_runs():
    text = (config.REPO_ROOT / ".gitignore").read_text(encoding="utf-8")
    assert "webapp/runs/" in text


# --------------------------------------------------------------- helpers


def _collect_text(obj) -> str:
    """Concatenate every string a Panel layout tree currently shows."""
    out: list[str] = []

    def walk(node):
        for child in getattr(node, "objects", []) or []:
            walk(child)
        for attr in ("object", "name", "value"):
            val = getattr(node, attr, None)
            if isinstance(val, str):
                out.append(val)

    walk(obj)
    return " | ".join(out)
