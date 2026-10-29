"""Tests for webapp.worker.protocol — the JSONL worker client.

Every subprocess test runs the real thing: a fake worker under
``sys.executable`` (tests/fake_worker.py), real pipes, the background
reader thread, real timeouts.  No Julia, no mocks.
"""

import os
import sys
from pathlib import Path

import pytest

from webapp.jsonflat import dumps
from webapp.scenario import Scenario
from webapp.worker.protocol import (
    Event,
    ProtocolError,
    WorkerProc,
    parse_event,
    run_command,
)

FAKE_WORKER = str(Path(__file__).resolve().parent / "fake_worker.py")
TIMEOUT = 10.0


def start_fake(tmp_path: Path, env=None) -> WorkerProc:
    proc = WorkerProc([sys.executable, FAKE_WORKER], tmp_path / "worker.log", env=env)
    proc.start()
    return proc


def read_events(proc: WorkerProc, n: int) -> list[Event]:
    events = [proc.read_event(timeout=TIMEOUT) for _ in range(n)]
    assert None not in events, "timed out waiting for worker events"
    return events


# ------------------------------------------------------------- pure parsing


def test_run_command_shape():
    scenario = Scenario(
        days=2.0,
        temperature_k=295.0,
        solver="fbdf",
        photolysis_mode="frozen",
        j_scale=1.5,
    )
    cmd = run_command("r9", "mozart", scenario, {"NO": 1e-9}, Path("/tmp/x.csv"))
    assert cmd == {
        "op": "run",
        "run_id": "r9",
        "mech": "mozart",
        "days": 2.0,
        "temperature_k": 295.0,
        "solver": "fbdf",
        "mode": "frozen",
        "j_scale": 1.5,
        "csv_out": "/tmp/x.csv",
        "xinit": {"NO": 1e-9},
    }


def test_parse_event_extracts_type_and_fields():
    ev = parse_event('{"type": "ready", "pid": 42}')
    assert ev == Event(type="ready", fields={"pid": 42})
    assert "type" not in ev.fields


def test_parse_event_malformed_raises():
    with pytest.raises(ProtocolError):
        parse_event("not json at all {")
    with pytest.raises(ProtocolError):
        parse_event('[1, 2]')  # valid JSON, but not an object
    with pytest.raises(ProtocolError):
        parse_event('{"pid": 123}')  # no "type" field
    with pytest.raises(ProtocolError):
        parse_event('{"type": 7}')  # "type" is not a string
    with pytest.raises(ProtocolError):
        parse_event("")  # empty line


# ---------------------------------------------------------- round trips


def test_roundtrip_run_command_and_events(tmp_path):
    proc = start_fake(tmp_path)
    try:
        assert proc.alive
        scenario = Scenario(
            days=4.0,
            temperature_k=298.0,
            photolysis_mode="diurnal",
            j_scale=1.0,
            solver="rodas5p",
        )
        cmd = run_command("r1", "cb05", scenario, {"NO": 0.5e-9}, tmp_path / "out.csv")
        proc.send(cmd)
        events = read_events(proc, 4)
        assert [e.type for e in events] == ["lowered", "progress", "progress", "done"]
        assert events[0].fields["mech"] == "cb05"
        assert events[1].fields == {"run_id": "r1", "t_s": 0.0, "t_end_s": 4.0 * 86400.0}
        assert events[3].fields["run_id"] == "r1"
        assert events[3].fields["rows"] == 577
    finally:
        proc.kill()
    assert proc.alive is False
    log = (tmp_path / "worker.log").read_text(encoding="utf-8")
    assert "start:" in log


def test_roundtrip_xinit_with_NO(tmp_path):
    proc = start_fake(tmp_path)
    try:
        cmd = run_command("r-no", "racm", Scenario(), {"NO": 0.5e-9}, tmp_path / "o.csv")
        wire = dumps(cmd)
        # On the wire the key stays a quoted string — never a YAML 1.1 bool.
        assert '"NO"' in wire
        proc.send(cmd)
        done = read_events(proc, 4)[-1]
        assert done.type == "done"
        xinit = done.fields["xinit"]  # harness echo of the received xinit
        assert set(xinit) == {"NO"}
        assert xinit["NO"] == pytest.approx(0.5e-9)
    finally:
        proc.kill()


def test_unknown_op_gets_error_event(tmp_path):
    proc = start_fake(tmp_path)
    try:
        proc.send({"op": "bogus", "run_id": "rx"})
        ev = proc.read_event(timeout=TIMEOUT)
        assert ev is not None
        assert ev.type == "error"
        assert ev.fields["run_id"] == "rx"
        assert "unknown op" in ev.fields["message"]
    finally:
        proc.kill()


def test_malformed_line_gets_error_event(tmp_path):
    proc = start_fake(tmp_path)
    try:
        # jsonflat cannot emit garbage, so write a raw line directly — the
        # worker's error channel must still come back as a parseable event.
        proc.proc.stdin.write("not json\n")
        proc.proc.stdin.flush()
        ev = proc.read_event(timeout=TIMEOUT)
        assert ev is not None
        assert ev.type == "error"
        assert "malformed command" in ev.fields["message"]
    finally:
        proc.kill()


def test_ping_gets_ready_with_child_pid(tmp_path):
    proc = start_fake(tmp_path)
    try:
        proc.send({"op": "ping"})
        ev = proc.read_event(timeout=TIMEOUT)
        assert ev is not None
        assert ev.type == "ready"
        assert ev.fields["pid"] == proc.proc.pid
    finally:
        proc.kill()


# --------------------------------------------------------- lifecycle


def test_read_event_timeout_returns_none(tmp_path):
    proc = start_fake(tmp_path)
    try:
        assert proc.read_event(timeout=0.2) is None
    finally:
        proc.kill()


def test_kill_sets_alive_false(tmp_path):
    proc = start_fake(tmp_path)
    assert proc.alive
    proc.kill()
    assert proc.alive is False
    proc.kill()  # idempotent


def test_junk_stdout_lines_logged_not_raised(tmp_path):
    # The junk text is assembled in the child so it never appears verbatim in
    # the "start:" log line (which echoes the full command).
    child = (
        "print('junk' + ' not' + ' json', flush=True); "
        "import json, os, sys; "
        "print(json.dumps({'type': 'ready', 'pid': os.getpid()}), flush=True); "
        "sys.stdin.readline()"
    )
    proc = WorkerProc([sys.executable, "-c", child], tmp_path / "junk.log")
    proc.start()
    try:
        ev = proc.read_event(timeout=TIMEOUT)
        assert ev is not None and ev.type == "ready"  # junk did not kill the reader
    finally:
        proc.kill()
    log = (tmp_path / "junk.log").read_text(encoding="utf-8")
    assert "junk line:" in log
    assert "junk not json" in log


def test_env_forwarded_to_child(tmp_path):
    child = (
        "import json, os, sys; "
        "print(json.dumps({'type': 'ready', 'pid': os.getpid(), "
        "'lru': os.environ.get('MECHBOX_LRU', 'unset')}), flush=True); "
        "sys.stdin.readline()"
    )
    proc = WorkerProc(
        [sys.executable, "-c", child],
        tmp_path / "env.log",
        env={**os.environ, "MECHBOX_LRU": "3"},
    )
    proc.start()
    try:
        ev = proc.read_event(timeout=TIMEOUT)
        assert ev is not None and ev.type == "ready"
        assert ev.fields["lru"] == "3"
    finally:
        proc.kill()
