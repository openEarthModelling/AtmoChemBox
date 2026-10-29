"""Tests for webapp.runmgr — the RunManager orchestration core.

Workers are fake: plain Python classes with the WorkerProc surface
(``start``/``send``/``read_event``/``kill``/``alive``), scripted per test —
no subprocess, no Julia.  X_INIT expansion at dispatch runs against the real
crosswalk / defaults / mechanism YAMLs (read-only).  Every manager gets its
own ``tmp_path`` runs dir, so nothing ever lands in ``webapp/runs/``.
"""

import json
import re
from collections import deque
from pathlib import Path

import pytest

from webapp import config
from webapp.runmgr import RunManager, RunRecord, default_worker_factory
from webapp.scenario import Scenario
from webapp.worker.protocol import Event, WorkerProc

TODAY = re.compile(r"r(\d{4}-\d{2}-\d{2})\.(\d{3})$")


# ------------------------------------------------------------- fake worker


def complete_run(worker, cmd):
    """A well-behaved worker: lower, progress twice, write the CSV, done."""
    csv = Path(cmd["csv_out"])
    csv.parent.mkdir(parents=True, exist_ok=True)
    csv.write_text("t_s,O3\n0.0,0.04\n", encoding="utf-8")
    worker.emit(
        Event("lowered", {"mech": cmd["mech"], "seconds": 0.4, "rss_gib": 1.2, "cached": False})
    )
    worker.emit(Event("progress", {"run_id": cmd["run_id"], "t_s": 0.0, "t_end_s": 100.0}))
    worker.emit(Event("progress", {"run_id": cmd["run_id"], "t_s": 50.0, "t_end_s": 100.0}))
    worker.emit(Event("done", {"run_id": cmd["run_id"], "rows": 577, "seconds": 3.1}))


def stall(worker, cmd):
    """Lower the mechanism but never finish — the run stays ``running``."""
    worker.emit(
        Event("lowered", {"mech": cmd["mech"], "seconds": 0.4, "rss_gib": 1.2, "cached": False})
    )


def fail_with(message):
    """Worker-side failure: an ``error`` event, worker stays alive."""

    def behavior(worker, cmd):
        worker.emit(Event("error", {"run_id": cmd["run_id"], "message": message}))

    return behavior


def die_mid_run(worker, cmd):
    """OOM / kill -9: one event, then the process is gone — no terminal."""
    worker.emit(
        Event("lowered", {"mech": cmd["mech"], "seconds": 0.4, "rss_gib": 1.2, "cached": False})
    )
    worker.alive = False


def done_then_die(worker, cmd):
    """Killed in the window after writing ``done``: the event is queued,
    the process is gone — the queued terminal must still win."""
    complete_run(worker, cmd)
    worker.alive = False


class FakeWorker:
    """The WorkerProc surface, scripted: one behavior consumed per send."""

    def __init__(self, default_behavior=None):
        self.default_behavior = default_behavior or complete_run
        self.behaviors: list = []
        self.events: deque[Event] = deque()
        self.sent: list[dict] = []
        self.starts = 0
        self.kills = 0
        self.alive = False

    def script(self, *behaviors):
        self.behaviors = list(behaviors)
        return self

    def start(self):
        self.starts += 1
        self.alive = True

    def send(self, cmd):
        self.sent.append(cmd)
        behavior = self.behaviors.pop(0) if self.behaviors else self.default_behavior
        behavior(self, cmd)

    def read_event(self, timeout=None):
        return self.events.popleft() if self.events else None

    def kill(self):
        self.kills += 1
        self.alive = False

    def emit(self, ev):
        self.events.append(ev)


class Factory:
    """Injectable ``worker_factory`` that records every call."""

    def __init__(self, maker=None):
        self.maker = maker or (lambda: FakeWorker())
        self.workers: list[FakeWorker] = []

    def __call__(self):
        worker = self.maker()
        self.workers.append(worker)
        return worker


def poll_until(mgr, predicate, rounds=20):
    for _ in range(rounds):
        mgr.poll()
        if predicate():
            return
    pytest.fail(f"condition not reached after {rounds} polls: "
                f"{[(r.run_id, r.status) for r in mgr.runs]}")


def status_on_disk(runs_dir, run_id) -> dict:
    return json.loads((runs_dir / run_id / "status.json").read_text(encoding="utf-8"))


def seed_record(runs_dir, run_id, mech, status, csv_exists=True) -> dict:
    """Write a run dir + status.json for a pre-existing index entry."""
    run_dir = runs_dir / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    record = {
        "run_id": run_id,
        "mech": mech,
        "status": status,
        "error": None,
        "started_at": "2026-10-29T10:00:00",
        "finished_at": None,
        "csv_relpath": f"{run_id}/box_states.csv",
        "config_relpath": f"{run_id}/config.json",
    }
    (run_dir / "status.json").write_text(json.dumps(record), encoding="utf-8")
    (run_dir / "config.json").write_text(
        json.dumps({"mech": mech, "scenario": Scenario().to_dict()}), encoding="utf-8"
    )
    if csv_exists:
        (run_dir / "box_states.csv").write_text("t_s,O3\n0.0,0.04\n", encoding="utf-8")
    return record


def write_index(runs_dir, records) -> None:
    (runs_dir / "index.json").write_text(
        json.dumps({"runs": records}), encoding="utf-8"
    )


# ---------------------------------------------------------------- launch


def test_launch_batch_creates_queued_records_and_dirs(tmp_path):
    factory = Factory()
    mgr = RunManager(tmp_path, factory, pool_size=2)
    scenario = Scenario(days=2.0, xinit_concepts={"ISOP_PARENT": 3e-9})
    ids = mgr.launch_batch(scenario, ["cbm4", "racm"])

    assert len(ids) == 2 and ids[0] != ids[1]
    for run_id in ids:
        assert TODAY.match(run_id), run_id
    assert [r.status for r in mgr.runs] == ["queued", "queued"]
    assert all(isinstance(r, RunRecord) for r in mgr.runs)

    for run_id, mech in zip(ids, ["cbm4", "racm"]):
        run_dir = tmp_path / run_id
        cfg = json.loads((run_dir / "config.json").read_text(encoding="utf-8"))
        assert cfg["mech"] == mech
        assert cfg["scenario"] == scenario.to_dict()
        assert status_on_disk(tmp_path, run_id)["status"] == "queued"

    index = json.loads((tmp_path / "index.json").read_text(encoding="utf-8"))
    entries = {r["run_id"]: r for r in index["runs"]}
    assert set(entries) == set(ids)
    entry = entries[ids[0]]
    assert entry["mech"] == "cbm4"
    assert entry["status"] == "queued"
    assert entry["csv_relpath"] == f"{ids[0]}/box_states.csv"
    assert entry["config_relpath"] == f"{ids[0]}/config.json"

    assert factory.workers == []  # nothing dispatched without poll()


# ------------------------------------------------------------- lifecycle


def test_poll_lifecycle_queued_to_done(tmp_path):
    factory = Factory()
    mgr = RunManager(tmp_path, factory, pool_size=2)
    scenario = Scenario(xinit_concepts={"ISOP_PARENT": 3e-9})
    ids = mgr.launch_batch(scenario, ["cbm4", "racm"])

    seen_transitions: list[str] = []
    mgr.param.watch(lambda *e: seen_transitions.append("runs"), "runs")

    poll_until(mgr, lambda: all(r.status == "done" for r in mgr.runs))

    for run_id in ids:
        assert status_on_disk(tmp_path, run_id)["status"] == "done"
        assert (tmp_path / run_id / "box_states.csv").exists()  # touched by fake
    for rec in mgr.runs:
        assert rec.started_at and rec.finished_at
        assert rec.error is None
    assert seen_transitions  # param watchers fire — the UI can watch `runs`
    assert not list(tmp_path.glob("**/*.tmp-*"))  # no atomic-write leftovers

    # one worker per pool slot, each carrying exactly one dispatched run
    assert len(factory.workers) == 2
    assert [len(w.sent) for w in factory.workers] == [1, 1]
    assert all(w.starts == 1 for w in factory.workers)

    by_mech = {cmd["mech"]: cmd for w in factory.workers for cmd in w.sent}
    cmd = by_mech["cbm4"]
    assert cmd["op"] == "run" and cmd["run_id"] == ids[0]
    assert cmd["csv_out"] == str(tmp_path / ids[0] / "box_states.csv")
    # X_INIT at dispatch = expand_xinit against the real crosswalk/defaults
    assert cmd["xinit"]["N2"] == pytest.approx(0.779)
    assert cmd["xinit"]["ISOP"] == pytest.approx(3e-9)  # concept applied
    assert by_mech["racm"]["xinit"]["ISO"] == pytest.approx(3e-9)

    assert mgr.progress[ids[0]] == pytest.approx(1.0)  # last progress -> done


# ---------------------------------------------------------------- cancel


def test_cancel_queued_and_running(tmp_path):
    factory = Factory(lambda: FakeWorker(default_behavior=stall))
    mgr = RunManager(tmp_path, factory, pool_size=2)
    ids = mgr.launch_batch(Scenario(), ["cbm4", "racm"])

    # queued cancel: never dispatched, no worker touched
    assert mgr.cancel(ids[0]) is True
    assert mgr.runs[0].status == "cancelled"
    assert status_on_disk(tmp_path, ids[0])["status"] == "cancelled"
    mgr.poll()
    dispatched = [c["run_id"] for w in factory.workers for c in w.sent]
    assert dispatched == [ids[1]]  # ids[0] never sent to any worker
    assert mgr.runs[1].status == "running"

    # running cancel: kill the worker, respawn a replacement via the factory
    worker = factory.workers[0]
    assert mgr.cancel(ids[1]) is True
    assert worker.kills == 1
    assert len(factory.workers) == 2  # respawn
    assert factory.workers[1].starts == 1
    assert mgr.runs[1].status == "cancelled"
    assert status_on_disk(tmp_path, ids[1])["status"] == "cancelled"

    # terminal / unknown runs cannot be cancelled
    assert mgr.cancel(ids[1]) is False
    assert mgr.cancel("r1999-01-01.999") is False

    # the replacement is a live pool member: next launch reuses it
    factory.workers[1].default_behavior = complete_run
    ids2 = mgr.launch_batch(Scenario(), ["cbm4"])
    poll_until(mgr, lambda: mgr.runs[-1].status == "done")
    assert len(factory.workers) == 2  # reused, no extra spawn
    assert [c["run_id"] for c in factory.workers[1].sent] == [ids2[0]]


# ----------------------------------------------------------------- error


def test_error_event_marks_failed_with_message(tmp_path):
    factory = Factory(lambda: FakeWorker(default_behavior=fail_with("solver diverged")))
    mgr = RunManager(tmp_path, factory, pool_size=1)
    ids = mgr.launch_batch(Scenario(), ["cbm4", "racm"])

    poll_until(mgr, lambda: all(r.status == "failed" for r in mgr.runs))

    for rec in mgr.runs:
        assert rec.status == "failed"
        assert "solver diverged" in rec.error
    assert status_on_disk(tmp_path, ids[0])["status"] == "failed"
    assert "solver diverged" in status_on_disk(tmp_path, ids[0])["error"]

    # an error event does not kill the worker: both runs used the same one
    assert len(factory.workers) == 1
    assert factory.workers[0].kills == 0
    assert len(factory.workers[0].sent) == 2


# ------------------------------------------------------- orphan recovery


def test_recover_orphans_quarantines_corrupt_index_and_missing_csv(tmp_path):
    factory = Factory()

    # (a) corrupt index.json: quarantine it, start empty, write a fresh one
    corrupt_dir = tmp_path / "corrupt"
    corrupt_dir.mkdir()
    (corrupt_dir / "index.json").write_text("{not json at all", encoding="utf-8")
    mgr = RunManager(corrupt_dir, factory)
    assert mgr.runs == []
    quarantined = list(corrupt_dir.glob("index.json.corrupt-*"))
    assert len(quarantined) == 1
    assert quarantined[0].read_text(encoding="utf-8") == "{not json at all"
    fresh = json.loads((corrupt_dir / "index.json").read_text(encoding="utf-8"))
    assert fresh == {"runs": []}

    # (b) valid index, inconsistent runs: done-without-CSV -> failed;
    #     running/queued (interrupted by the restart) -> failed
    mixed = tmp_path / "mixed"
    mixed.mkdir()
    records = [
        seed_record(mixed, "r2026-01-02.001", "cbm4", "done", csv_exists=False),
        seed_record(mixed, "r2026-01-02.002", "racm", "done", csv_exists=True),
        seed_record(mixed, "r2026-01-02.003", "cbm4", "running"),
        seed_record(mixed, "r2026-01-02.004", "cbm4", "queued"),
    ]
    write_index(mixed, records)

    mgr2 = RunManager(mixed, factory)
    by_id = {r.run_id: r for r in mgr2.runs}
    assert by_id["r2026-01-02.001"].status == "failed"
    assert "CSV" in by_id["r2026-01-02.001"].error
    assert by_id["r2026-01-02.002"].status == "done"  # healthy record untouched
    assert by_id["r2026-01-02.002"].error is None
    for run_id in ("r2026-01-02.003", "r2026-01-02.004"):
        assert by_id[run_id].status == "failed"
        assert "restart" in by_id[run_id].error

    on_disk = status_on_disk(mixed, "r2026-01-02.001")
    assert on_disk["status"] == "failed" and "CSV" in on_disk["error"]
    index = json.loads((mixed / "index.json").read_text(encoding="utf-8"))
    disk_by_id = {r["run_id"]: r for r in index["runs"]}
    assert disk_by_id["r2026-01-02.001"]["status"] == "failed"
    assert disk_by_id["r2026-01-02.003"]["status"] == "failed"


# ---------------------------------------------------------- worker death


def test_worker_death_mid_run_marks_failed_and_respawns(tmp_path):
    factory = Factory(lambda: FakeWorker(default_behavior=die_mid_run))
    mgr = RunManager(tmp_path, factory, pool_size=1)
    ids = mgr.launch_batch(Scenario(), ["cbm4"])

    mgr.poll()  # dispatch (worker dies mid-run), then collect detects it

    rec = mgr.runs[0]
    assert rec.status == "failed"
    assert rec.error == "worker died"
    assert status_on_disk(tmp_path, ids[0])["status"] == "failed"
    assert len(factory.workers) == 2  # replacement respawned, capacity restored
    assert factory.workers[0].alive is False  # died on its own
    assert factory.workers[1].alive is True  # respawned and started

    # the pool still works: next launch dispatches on the replacement
    factory.workers[1].default_behavior = complete_run  # replacement is healthy
    ids2 = mgr.launch_batch(Scenario(), ["racm"])
    poll_until(mgr, lambda: mgr.runs[-1].status == "done")
    assert (tmp_path / ids2[0] / "box_states.csv").exists()
    assert len(factory.workers) == 2  # reuse, not another spawn


def test_worker_death_after_done_honors_queued_terminal(tmp_path):
    """Review round 1: a worker that dies after writing ``done`` has the
    terminal event still queued on the pipe — the run must end ``done``,
    not ``failed``, and the dead worker is respawned regardless."""
    factory = Factory(lambda: FakeWorker(default_behavior=done_then_die))
    mgr = RunManager(tmp_path, factory, pool_size=1)
    ids = mgr.launch_batch(Scenario(), ["cbm4"])

    mgr.poll()  # dispatch, then collect on a dead worker with a queued done

    rec = mgr.runs[0]
    assert rec.status == "done"
    assert rec.error is None
    assert (tmp_path / ids[0] / "box_states.csv").exists()
    assert status_on_disk(tmp_path, ids[0])["status"] == "done"
    assert mgr.progress[ids[0]] == pytest.approx(1.0)
    assert len(factory.workers) == 2  # dead worker still replaced
    assert factory.workers[0].alive is False
    assert factory.workers[1].alive is True


# --------------------------------------------------------- clone config


def test_clone_config_rebuilds_scenario(tmp_path):
    mgr = RunManager(tmp_path, Factory(), pool_size=1)
    scenario = Scenario(
        days=2.0,
        temperature_k=305.0,
        j_scale=1.5,
        xinit_concepts={"ISOP_PARENT": 3e-9, "NO": 0.6e-9},
        xinit_overrides={"cbm4": {"ISOP": 5e-9}},
    )
    ids = mgr.launch_batch(scenario, ["cbm4"])

    clone = mgr.clone_config(ids[0])
    assert clone == scenario
    assert clone.to_dict() == scenario.to_dict()

    with pytest.raises(KeyError):
        mgr.clone_config("r1999-01-01.999")


# ------------------------------------------------------------- run ids


def test_run_id_format_increments(tmp_path):
    mgr = RunManager(tmp_path, Factory())
    first = mgr.next_run_id()
    assert re.fullmatch(r"r\d{4}-\d{2}-\d{2}\.001", first)
    prefix = first.rsplit(".", 1)[0]  # "r<today>"
    assert mgr.next_run_id() == f"{prefix}.002"

    ids = mgr.launch_batch(Scenario(), ["cbm4"])  # consumes .003
    assert ids == [f"{prefix}.003"]
    assert mgr.next_run_id() == f"{prefix}.004"

    # a restarted manager derives the counter from the on-disk index
    mgr2 = RunManager(tmp_path, Factory())
    assert [r.run_id for r in mgr2.runs] == ids
    assert mgr2.next_run_id() == f"{prefix}.004"


# ------------------------------------------------------------ preflight


def test_preflight_warnings_name_mech_and_write_nothing(tmp_path):
    mgr = RunManager(tmp_path, Factory())
    scenario = Scenario(
        xinit_concepts={"ISOP_PARENT": 3e-9, "NO_SUCH_CONCEPT": 1e-9},
        xinit_overrides={"cbm4": {"NOSUCH": 1e-9}},
    )

    warnings = mgr.preflight_warnings(scenario, ["cbm4", "racm"])

    cbm4_warnings = [w for w in warnings if w.startswith("cbm4:")]
    racm_warnings = [w for w in warnings if w.startswith("racm:")]
    assert any("NO_SUCH_CONCEPT" in w for w in cbm4_warnings)
    assert any("NOSUCH" in w for w in cbm4_warnings)
    assert racm_warnings == [  # only the unmapped concept
        "racm: concept NO_SUCH_CONCEPT has no crosswalk mapping"
    ]
    assert not any(w.startswith("ISOP") for w in warnings)  # mapped concept is silent
    assert list(tmp_path.iterdir()) == []  # preflight never writes

    unknown = mgr.preflight_warnings(Scenario(), ["not_a_mech"])
    assert unknown == ["not_a_mech: unknown mechanism (no species YAML or X_INIT defaults)"]


# ------------------------------------------------------ default factory


def test_default_worker_factory_shape(tmp_path):
    proc = default_worker_factory(tmp_path)
    assert isinstance(proc, WorkerProc)
    assert proc.cmd == config.WORKER_CMD + [str(config.WORKER_SCRIPT)]
    assert proc.log_path == tmp_path / "worker.log"
    assert proc.env is not None
    assert proc.env["MECHBOX_LRU"] == str(config.LRU_CAP)
    assert proc.alive is False  # constructed, not started — no subprocess
