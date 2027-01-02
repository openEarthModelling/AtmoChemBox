"""Exercise the benchmark driver without the machine-specific M9.1 bundle or Julia."""

import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

TOOLS = Path(__file__).resolve().parents[1] / "tools"


@pytest.fixture
def runner(monkeypatch):
    monkeypatch.syspath_prepend(str(TOOLS))
    import run_interface_benchmarks
    return run_interface_benchmarks


@pytest.fixture
def cli(tmp_path):
    (tmp_path / "frozen").mkdir()
    (tmp_path / "frozen/worker.jl").touch()

    def call(*args):
        return subprocess.run([sys.executable, "-B", TOOLS / "run_interface_benchmarks.py",
                               "--performance", tmp_path, *args], text=True, capture_output=True)
    return call


def test_screen_groups_and_formal_isolation(cli, tmp_path):
    screen = json.loads(cli("screen", "--plan").stdout)
    assert screen["rounds"] == 1
    assert screen["groups"] == [["h2", "gri", "ffcm", "pt"], ["geos"], ["aramco"]]
    formal = json.loads(cli("formal", "--plan").stdout)
    assert formal["rounds"] == 5
    assert formal["groups"] == [[case] for group in screen["groups"] for case in group]
    diag = json.loads(cli("diagnose", "--strict", "--cases", "ffcm", "--plan").stdout)
    assert diag["groups"] == [["ffcm"]] and diag["strict"] and diag["rounds"] == 1
    assert list(tmp_path.iterdir()) == [tmp_path / "frozen"]


@pytest.mark.parametrize("argv", [
    ("diagnose", "--cases", "gri", "h2"),
    ("screen", "--strict", "--cases", "pt"),
    ("formal", "--label", "../bad"),
    ("formal", "--cases", "pt", "pt"),
    ("replay",),
    ("replay", "--label", "steady", "--strict"),
])
def test_invalid_requests_are_rejected_before_launch(cli, argv):
    assert cli(*argv, "--plan").returncode == 2


def test_refuse_to_reuse_evidence(cli, tmp_path):
    (tmp_path / "old").mkdir()
    (tmp_path / "old-gri.log").write_text("evidence")
    for mode in ("screen", "formal"):
        result = cli(mode, "--cases", "gri", "--label", "old")
        assert result.returncode == 2 and "already exists" in result.stderr
    assert (tmp_path / "old-gri.log").read_text() == "evidence"


@pytest.mark.parametrize("fail", [False, True])
def test_only_measurement_is_exclusive(runner, tmp_path, fail):
    lock = tmp_path / "run.lock"
    calls = []

    def gate():
        with runner.activity_lock(lock, timeout=0):
            calls.append("sample")

    def measure():
        with pytest.raises(TimeoutError):
            with runner.activity_lock(lock, timeout=0):
                pytest.fail("started a functional test during measurement")
        calls.append("measure")
        if fail:
            raise RuntimeError("interrupted")

    def run(label, root, case):
        for _ in range(5):
            sched.gate()
            sched.guarded()
            with runner.activity_lock(lock, timeout=0):
                calls.append("released")

    sched = SimpleNamespace(BASE=tmp_path, run=run, gate=gate, guarded=measure)
    if fail:
        with pytest.raises(RuntimeError, match="interrupted"):
            runner.run_rounds(sched, "batch", tmp_path, "gri")
        assert calls == ["sample", "measure"]
    else:
        runner.run_rounds(sched, "batch", tmp_path, "gri")
        assert calls == ["sample", "measure", "released"] * 5
    assert sched.gate is gate and sched.guarded is measure
    with runner.activity_lock(lock, timeout=0):
        pass


@pytest.mark.parametrize(("original", "bounds", "expected"), [
    ("IN_TARGET", ["PASS", "PASS"], "IN_TARGET"),
    ("OVER", ["PASS", "PASS"], "OVER"),
    ("IN_TARGET", ["PASS"], "HOT_UNCONFIRMED"),
    ("IN_TARGET", ["PASS", "UNKNOWN"], "HOT_UNCONFIRMED"),
    ("IN_TARGET", ["PASS", "FAIL"], "HOT_UNCONFIRMED"),
    ("INVALID", [], "INVALID"),
])
def test_formal_verdict_requires_complete_hot_evidence(runner, tmp_path, monkeypatch, original, bounds, expected):
    def inspect(folder):
        return dict(status=original, valid=original != "INVALID", above=[],
                    metrics={"hot_s": {"old": [2]}})

    def pairs(folder):
        assert original != "INVALID"
        return (dict(status=key) for key in bounds)

    monkeypatch.setitem(sys.modules, "inspect_run", SimpleNamespace(inspect=inspect))
    monkeypatch.setitem(sys.modules, "bounds", SimpleNamespace(pairs=pairs))
    assert runner.verdict(tmp_path)["status"] == expected


def test_screen_keeps_timing_separate_from_trajectory_check(runner, tmp_path, monkeypatch):
    def checkdir(path, case, n, root):
        assert n == 1
        stats = {"hot_s": [2 if path.parent.name == "new" else 1], "hot_bytes": [12]}
        return stats, [], {"A"}

    def interval(case, old, new, r, q):
        return 0., 0.6 + r + q

    report = SimpleNamespace(TARGETS={"hot_s": .1, "hot_bytes": .1}, checkdir=checkdir,
                             compare_states=lambda *args: (0.6, "A", "0.05"))
    monkeypatch.setitem(sys.modules, "frozen.report", report)
    monkeypatch.setitem(sys.modules, "bounds", SimpleNamespace(interval=interval))
    for side in ("new", "old"):
        (tmp_path / side / "gri").mkdir(parents=True)
        (tmp_path / side / "gri/run.log").write_text("REPEAT hot1 max_ratio=0.1\n")
    result = runner.check_screen(tmp_path, "gri", tmp_path)
    assert result["status"] == "SCREEN_OK"
    assert result["single_sample_alerts"] == ["hot_s"]
    (tmp_path / "new/gri/run.log").write_text("REPEAT hot1 max_ratio=0.5\n")
    assert runner.check_screen(tmp_path, "gri", tmp_path)["status"] == "CHECK"
    (tmp_path / "new/gri/run.log").write_text("")
    with pytest.raises(ValueError):
        runner.check_screen(tmp_path, "gri", tmp_path)


def test_worker_failure_stops_the_other_version(runner, monkeypatch, tmp_path):
    from threading import Event

    active = Event()
    stopped = Event()

    def side(folder, batch, version, root, host, worker, profile, stop):
        if version == "new":
            assert active.wait(2)
            raise MemoryError("reserve reached")
        active.set()
        for _ in range(200):
            if stop():
                stopped.set()
                return 1
            stopped.wait(.01)
        pytest.fail("peer did not stop")

    monkeypatch.setattr(runner, "screen_side", side)
    with pytest.raises(MemoryError, match="reserve reached"):
        runner.screen_pair(tmp_path, ["gri"], None, None, None, False, lambda: 0)
    assert stopped.is_set()
