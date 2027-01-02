"""Exercise shared resource admission and cancellation without starting Julia."""

import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Event

import pytest

from test_interface_regression import cli, quick

TOOLS = Path(__file__).resolve().parents[1] / "tools"


@pytest.fixture
def scheduler(monkeypatch):
    monkeypatch.syspath_prepend(str(TOOLS))
    import interface_scheduler
    return interface_scheduler


def test_cgroup_parent_budget(scheduler, monkeypatch):
    limits = {
        "/proc/meminfo": "MemTotal: 257000000 kB\nMemAvailable: 120000000 kB",
        "/proc/self/cgroup": "0::/user.slice/user-10.slice/app.scope",
        "/sys/fs/cgroup/user.slice/user-10.slice/app.scope/memory.max": "max",
        "/sys/fs/cgroup/user.slice/user-10.slice/memory.max": "48000000000",
        "/sys/fs/cgroup/user.slice/user-10.slice/memory.current": "13000000000",
        "/sys/fs/cgroup/user.slice/memory.max": "max",
        "/sys/fs/cgroup/memory.max": "max",
    }
    monkeypatch.setattr(Path, "read_text", lambda self: limits[str(self)])
    assert scheduler.memory_status() == (48 * scheduler.GB, 13 * scheduler.GB)


def test_memory_gates_allow_smaller_work_and_release_lock(scheduler, tmp_path, monkeypatch):
    lock = tmp_path / "test.lock"
    gb = scheduler.GB
    monkeypatch.setattr(scheduler, "memory_status", lambda: (48 * gb, 12 * gb))
    with scheduler.job_slot(lock, 24 * gb):
        with scheduler.job_slot(lock, 6 * gb):
            with pytest.raises(TimeoutError, match="memory busy"):
                with scheduler.job_slot(lock, gb, timeout=0):
                    pytest.fail("oversubscribed the shared user budget")
        with scheduler.job_slot(lock, 4 * gb):
            pass
    with pytest.raises(ValueError):
        with scheduler.job_slot(lock, 48 * gb):
            pytest.fail("job larger than available capacity")
    with scheduler.activity_lock(lock, exclusive=True, timeout=0):
        with pytest.raises(TimeoutError):
            with scheduler.job_slot(lock, gb, timeout=0):
                pytest.fail("started during formal timing")
    monkeypatch.setattr(scheduler, "memory_status", lambda: (None, None))
    with scheduler.job_slot(lock, 1) as started:
        started(os.getpid())
        with pytest.raises(TimeoutError, match="budget unavailable"):
            with scheduler.job_slot(lock, 1, timeout=0):
                pytest.fail("parallel job with unknown memory budget")


def test_waiting_timer_blocks_next_functional_check(scheduler, tmp_path):
    lock = tmp_path / "activity"
    holding = Event()
    release = Event()

    def timer():
        with scheduler.activity_lock(lock, exclusive=True, timeout=3):
            holding.set()
            assert release.wait(3)

    with ThreadPoolExecutor(max_workers=1) as pool:
        try:
            with scheduler.activity_lock(lock):
                task = pool.submit(timer)
                for _ in range(100):
                    try:
                        with scheduler.activity_lock(lock, timeout=0):
                            pass
                    except TimeoutError:
                        break
                    time.sleep(0.01)
                else:
                    pytest.fail("waiting timer was bypassed")
                assert not holding.is_set()
            assert holding.wait(3)
            with pytest.raises(SystemExit) as stopped:
                with scheduler.job_slot(lock, 1, stop=lambda: signal.SIGHUP):
                    pytest.fail("started after cancellation")
            assert stopped.value.code == 128 + signal.SIGHUP
        finally:
            release.set()
        task.result()
    with scheduler.job_slot(lock, 1, timeout=0):
        pass


def test_oversized_functional_estimate_runs_alone(scheduler, tmp_path, monkeypatch):
    lock = tmp_path / "activity"
    gb = scheduler.GB
    monkeypatch.setattr(scheduler, "memory_status", lambda: (8 * gb, gb))
    with scheduler.job_slot(lock, gb):
        with pytest.raises(TimeoutError):
            with scheduler.job_slot(lock, 24 * gb, timeout=0, allow_solo=True):
                pytest.fail("oversized check started with an active job")
    with scheduler.job_slot(lock, 24 * gb, timeout=0, allow_solo=True):
        with pytest.raises(TimeoutError):
            with scheduler.job_slot(lock, gb, timeout=0):
                pytest.fail("oversized check admitted another job")


def test_process_reservation_reclaimed_after_crash(scheduler, tmp_path, monkeypatch):
    lock = tmp_path / "test.lock"
    monkeypatch.setattr(scheduler, "memory_status", lambda: (48 * scheduler.GB, 12 * scheduler.GB))
    command = """import sys
from interface_scheduler import job_slot
with job_slot(sys.argv[1], 1):
    print('started', flush=True)
    sys.stdin.readline()
"""
    with scheduler.child_process([sys.executable, "-B", "-c", command, lock], cwd=TOOLS,
                                 stdin=subprocess.PIPE, stdout=subprocess.PIPE) as child:
        assert child.stdout.readline() == b"started\n"
        with pytest.raises(TimeoutError):
            with scheduler.job_slot(lock, 30 * scheduler.GB, timeout=0):
                pytest.fail("did not account for another process")
        child.kill()
        child.wait()
    with scheduler.job_slot(lock, 30 * scheduler.GB, timeout=0):
        pass


def test_scheduler_overlaps_independent_jobs_and_respects_dependencies(scheduler, tmp_path, monkeypatch):
    from run_interface_regression import Check, run_checks
    monkeypatch.setattr(scheduler, "memory_status", lambda: (48 * scheduler.GB, 12 * scheduler.GB))
    barrier = """import time, sys
from pathlib import Path
Path(sys.argv[1]).touch()
for i in range(200):
    if Path(sys.argv[2]).exists():
        break
    time.sleep(0.01)
else:
    sys.exit(1)
"""
    def task(name, source, *args, requires=()):
        return Check(name, "M1", [sys.executable, "-c", source, *args], requires)

    plan = [task("environment", "pass"),
            task("first", barrier, "A", "B"),
            task("second", barrier, "B", "A"),
            task("failing", "raise SystemExit(7)"),
            task("dependent", "raise SystemExit(1)", requires=("failing",)),
            task("both", "from pathlib import Path; assert Path('first.json').is_file() and "
                 "Path('second.json').is_file()", requires=("first", "second"))]
    run_checks(plan, tmp_path, tmp_path, 2, tmp_path / "test.lock", 5)
    assert not (tmp_path / "dependent.log").exists()
    for name in ("environment", "first", "second", "both", "failing"):
        receipt = json.loads((tmp_path / f"{name}.json").read_text())
        assert receipt["exit"] == (7 if name == "failing" else 0)
        assert receipt["start_time_s"] > 0 and receipt["elapsed_s"] > 0


def test_cancel_stops_child_group_and_releases_lock(scheduler, tmp_path):
    lock = tmp_path / "activity"
    probe = tmp_path / "child"
    command = """import sys, time
from interface_scheduler import job_slot, cancel_on_signal, child_process
nested = '''import signal, sys, time
from interface_scheduler import activity_lock
signal.signal(signal.SIGTERM, signal.SIG_IGN)
with activity_lock(sys.argv[1], exclusive=True):
    print("ready", flush=True)
    time.sleep(10)
'''
with cancel_on_signal() as stop, job_slot(sys.argv[1], 1, stop=stop) as started:
    with child_process([sys.executable, "-B", "-c", nested, sys.argv[2]]) as proc:
        started(proc.pid)
        while not stop():
            time.sleep(.01)
        raise SystemExit(128 + stop())
"""
    with scheduler.child_process([sys.executable, "-B", "-c", command, lock, probe], cwd=TOOLS,
                                 stdout=subprocess.PIPE) as child:
        assert child.stdout.readline() == b"ready\n"
        child.terminate()
        assert child.wait(timeout=5) == 128 + signal.SIGTERM
    with scheduler.activity_lock(lock, exclusive=True, timeout=1):
        with scheduler.activity_lock(probe, exclusive=True, timeout=1):
            pass


def test_alternate_host_runs_its_report_and_records_scheduler(quick, tmp_path):
    cms, output, args = quick
    host = tmp_path / "other host"
    subprocess.run(["git", "clone", "-q", cms, host], check=True)
    tool = host / "tools/run_interface_regression.py"
    tool.parent.mkdir(parents=True)
    tool.write_text("import sys, pathlib\nassert sys.argv[1] == 'report'\n"
                    "(pathlib.Path(sys.argv[2]) / 'reported').write_text(str(pathlib.Path.cwd()))")
    validator = host / "julia_runner/test/check_soot_regression.py"
    validator.parent.mkdir(parents=True)
    shutil.copyfile(TOOLS.parent / validator.relative_to(host), validator)
    lock = tmp_path / "shared.lock"
    result = cli(*args[:-2], "--host", host, "--activity-lock", lock)
    assert result.returncode == 0, result.stderr
    assert (output / "reported").read_text() == str(host)
    run = json.loads((output / "run.json").read_text())
    assert run["host"]["path"] == str(host)
    assert run["activity_lock"] == str(lock)
    assert run["jobs"] == min(4, os.cpu_count() or 1)
    assert run["runner"] == {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                             for path in (TOOLS / "run_interface_regression.py", TOOLS / "interface_scheduler.py")}
    assert json.loads((output / "soot-accuracy.json").read_text())["exit"] == 0
