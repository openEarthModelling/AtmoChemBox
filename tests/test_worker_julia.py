"""Slow end-to-end test: the REAL persistent Julia worker (Task 6).

Spawns ``webapp/worker/worker.jl`` exactly the way RunManager's default
factory does (``config.WORKER_CMD + [worker.jl]``, ``MECHBOX_LRU`` in the
child env — pinned to 1 here so eviction is exercised) and drives one full
session over the JSONL protocol:

    ping -> ready{pid}
    run cbm4 (frozen, days=0.5) -> lowered{cached=false} -> progress* -> done
    run cbm4 again            -> lowered{cached=true}  -> progress* -> done
    lower cbm4                -> lowered{cached=true}
    run unknown mechanism     -> error{run_id, message}
    ping                      -> ready   (the loop CONTINUES after an error)
    lower nmhc9, lower cbm4   -> both cached=false (cap-1 LRU evicted cbm4)

Plus the on-disk contract: the CSV exists, its header starts ``t_s,`` and the
O3 column pandas reads out of it is finite.  No fidelity comparison — runs
from a dict xinit legitimately differ from the driver-literal reference runs
by ~1e-4 in trace species over 12 h (1-ulp double differences amplified by
stiff radical chemistry), so the assertions here are event/CSV shape only.
"""

import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from webapp import config
from webapp.scenario import Scenario
from webapp.worker.protocol import WorkerProc, run_command

#: Cold start (julia + preload + GEOS_Chem_Gas/BoxCore includes) is 1-3 min.
READY_TIMEOUT = 420.0
#: One cbm4 frozen half-day solve (lowering included on the first run).
RUN_TIMEOUT = 900.0

XINIT = {"O3": 40e-9, "NO": 0.5e-9, "N2": 0.779}


def _log_tail(path: Path, n: int = 20) -> str:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return "<no worker log>"
    return "\n".join(lines[-n:])


def _read_until(proc: WorkerProc, pred, timeout: float, what: str):
    """Next event matching ``pred``, failing fast once the worker is dead."""
    deadline = time.monotonic() + timeout
    while True:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            break
        ev = proc.read_event(timeout=min(2.0, remaining))
        if ev is not None and pred(ev):
            return ev
        if not proc.alive:
            while True:  # drain anything queued before death
                ev = proc.read_event(timeout=0.2)
                if ev is None:
                    break
                if pred(ev):
                    return ev
            break
    raise AssertionError(
        f"timed out after {timeout:.0f}s waiting for {what} "
        f"(alive={proc.alive})\nworker log tail:\n{_log_tail(proc.log_path)}"
    )


def _read_run_events(proc: WorkerProc, timeout: float) -> list:
    """Events of one run, in arrival order, through its terminal event."""
    events = []
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        ev = proc.read_event(timeout=2.0)
        if ev is not None:
            events.append(ev)
            if ev.type in ("done", "error"):
                return events
        elif not proc.alive:
            ev = proc.read_event(timeout=0.2)
            if ev is None:
                break
            events.append(ev)
            if ev.type in ("done", "error"):
                return events
    raise AssertionError(
        f"no terminal event within {timeout:.0f}s; saw "
        f"{[e.type for e in events]}\nworker log tail:\n{_log_tail(proc.log_path)}"
    )


@pytest.mark.slow
def test_julia_worker_session(tmp_path):
    proc = WorkerProc(
        config.WORKER_CMD + [str(config.WORKER_SCRIPT)],
        tmp_path / "worker.log",
        env={**os.environ, "MECHBOX_LRU": "1"},  # cap 1: exercises eviction
    )
    proc.start()
    try:
        assert proc.alive

        # -- ready at startup, then ping -> ready{pid} ---------------------
        ev = _read_until(proc, lambda e: e.type == "ready", READY_TIMEOUT, "startup ready")
        assert ev.fields["pid"] == proc.proc.pid
        proc.send({"op": "ping"})
        ev = _read_until(proc, lambda e: e.type == "ready", 60.0, "ping ready")
        assert ev.fields["pid"] == proc.proc.pid

        # -- run 1: cbm4 frozen half day ----------------------------------
        csv1 = tmp_path / "run1.csv"
        scenario = Scenario(days=0.5, photolysis_mode="frozen")
        proc.send(run_command("r1", "cbm4", scenario, XINIT, csv1))
        events = _read_run_events(proc, RUN_TIMEOUT)
        assert [e.type for e in events] == ["lowered"] + ["progress"] * (len(events) - 2) + ["done"], (
            [e.type for e in events]
        )

        assert len(events) >= 3, "expected at least one progress event"

        lowered = events[0].fields
        assert lowered["mech"] == "cbm4"
        assert lowered["cached"] is False
        assert lowered["seconds"] >= 0.0
        assert lowered["rss_gib"] > 0.0  # sizing signal for Task 9

        t_end = 0.5 * 86400.0
        for ev in events[1:-1]:
            assert ev.type == "progress"
            assert ev.fields["run_id"] == "r1"
            assert ev.fields["t_end_s"] == pytest.approx(t_end)
            assert 0.0 <= ev.fields["t_s"] <= t_end

        done = events[-1]
        assert done.fields["run_id"] == "r1"
        assert done.fields["rows"] > 0
        assert done.fields["seconds"] > 0.0
        print(
            f"run1: lowered in {lowered['seconds']:.1f} s "
            f"(rss {lowered['rss_gib']:.2f} GiB), {len(events) - 2} progress events, "
            f"done rows={done.fields['rows']} in {done.fields['seconds']:.1f} s"
        )

        # -- CSV contract --------------------------------------------------
        assert csv1.is_file()
        with open(csv1, encoding="utf-8") as f:
            assert f.readline().startswith("t_s,")
        df = pd.read_csv(csv1)
        assert len(df) == done.fields["rows"]
        assert np.isfinite(df["O3"].to_numpy()).all()

        # -- run 2: identical -> the lowered system comes from the LRU -----
        csv2 = tmp_path / "run2.csv"
        proc.send(run_command("r2", "cbm4", scenario, XINIT, csv2))
        events = _read_run_events(proc, RUN_TIMEOUT)
        assert events[0].type == "lowered"
        assert events[0].fields["mech"] == "cbm4"
        assert events[0].fields["cached"] is True
        assert events[-1].type == "done"
        assert events[-1].fields["run_id"] == "r2"
        assert csv2.is_file()

        # -- explicit lower op -> lowered{cached=true} (Task 9's warmup) ---
        proc.send({"op": "lower", "mech": "cbm4"})
        ev = _read_until(proc, lambda e: e.type == "lowered", 60.0, "lowered")
        assert ev.fields["mech"] == "cbm4"
        assert ev.fields["cached"] is True
        assert ev.fields["rss_gib"] > 0.0

        # -- unknown mechanism -> error{run_id, message}, loop CONTINUES ---
        csv3 = tmp_path / "run3.csv"
        proc.send(run_command("r3", "no_such_mechanism", scenario, XINIT, csv3))
        events = _read_run_events(proc, RUN_TIMEOUT)
        assert [e.type for e in events] == ["error"]
        assert events[0].fields["run_id"] == "r3"
        assert "no_such_mechanism" in events[0].fields["message"]
        assert not csv3.exists()

        proc.send({"op": "ping"})
        ev = _read_until(proc, lambda e: e.type == "ready", 60.0, "ready after error")
        assert ev.fields["pid"] == proc.proc.pid

        # -- LRU eviction (cap 1): loading a second mechanism drops cbm4 ----
        proc.send({"op": "lower", "mech": "nmhc9"})
        ev = _read_until(proc, lambda e: e.type == "lowered", 300.0, "lowered nmhc9")
        assert ev.fields["mech"] == "nmhc9"
        assert ev.fields["cached"] is False
        proc.send({"op": "lower", "mech": "cbm4"})
        ev = _read_until(proc, lambda e: e.type == "lowered", 300.0, "cbm4 re-lowered")
        assert ev.fields["cached"] is False, "cap-1 LRU should have evicted cbm4"
    finally:
        proc.kill()
    log = (tmp_path / "worker.log").read_text(encoding="utf-8", errors="replace")
    assert "start:" in log
