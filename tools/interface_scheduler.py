"""Resource admission for functional checks and isolated timing runs on a shared host."""

import os
import signal
import subprocess
import tempfile
import time
from contextlib import ExitStack, contextmanager
from pathlib import Path

GB = 10**9


def default_lock():
    directory = Path(tempfile.gettempdir()) / f"chemmechsim-{os.getuid()}"
    directory.mkdir(mode=0o700, exist_ok=True)
    if directory.is_symlink() or directory.stat().st_uid != os.getuid() or directory.stat().st_mode & 0o077:
        raise ValueError(f"expected a private activity lock directory at {directory}")
    return directory / "activity.lock"


def memory_status():
    """Return the effective limit and usage in bytes, including parent cgroup limits."""
    budgets = []
    try:
        fields = dict(line.split(":", 1) for line in Path("/proc/meminfo").read_text().splitlines())
        total, available = (int(fields[k].split()[0]) * 1024 for k in ("MemTotal", "MemAvailable"))
        budgets.append((total, total - available))
    except (OSError, KeyError, ValueError):
        pass
    try:
        groups = Path("/proc/self/cgroup").read_text().splitlines()
        relative = next(row[3:] for row in groups if row.startswith("0::"))
        root = Path("/sys/fs/cgroup")
        path = root / os.path.normpath(relative).lstrip("/")
        while True:
            try:
                limit = (path / "memory.max").read_text().strip()
                if limit != "max":
                    budgets.append((int(limit), int((path / "memory.current").read_text())))
            except (OSError, ValueError):
                pass
            if path == root:
                break
            path = path.parent
    except (OSError, StopIteration):
        pass
    return min(budgets, key=lambda pair: pair[0] - pair[1]) if budgets else (None, None)


def _acquire(file, exclusive, deadline, stop=None):
    import fcntl
    flags = fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH
    if deadline is None and stop is None:
        fcntl.flock(file, flags)
        return
    while True:
        if stop is not None and (signum := stop()):
            raise SystemExit(128 + signum)
        try:
            fcntl.flock(file, flags | fcntl.LOCK_NB)
            return
        except BlockingIOError:
            if deadline is not None and time.monotonic() >= deadline:
                raise TimeoutError(f"waiting for activity lock {file.name}") from None
            time.sleep(0.1)


@contextmanager
def activity_lock(path, exclusive=False, timeout=None, stop=None):
    """A waiting timer closes the turnstile to new readers while existing checks finish."""
    if path is None:
        yield
        return
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    deadline = None if timeout is None else time.monotonic() + timeout
    with path.open("a") as locked:
        with path.with_name(path.name + ".turnstile").open("a") as turn:
            _acquire(turn, exclusive, deadline, stop)
            _acquire(locked, exclusive, deadline, stop)
        yield


def _anonymous_rss(pid):
    if pid.isdecimal():
        try:
            for row in Path(f"/proc/{pid}/status").read_text().splitlines():
                if row.startswith("RssAnon:"):
                    return int(row.split()[1]) * 1024
        except OSError:
            pass
    return 0


def _unspent(directory, credit_rss):
    """Sum outstanding reservations, crediting anonymous RSS already in memory.current."""
    reserved = 0
    for entry in directory.glob("slot-*"):
        try:
            with entry.open() as source:
                try:
                    _acquire(source, True, 0)
                except TimeoutError:
                    amount = int(entry.name.split("-")[1])
                    rss = _anonymous_rss(source.read().strip()) if credit_rss else 0
                    reserved += max(0, amount - rss)
                else:
                    entry.unlink(missing_ok=True)  # owner exited without releasing the slot
        except FileNotFoundError:
            continue
    return reserved


def _reserve(stack, path, need_bytes, allow_solo):
    directory = path.with_name(path.name + ".reservations")
    directory.mkdir(mode=0o700, exist_ok=True)
    with (directory / "admit").open("a") as gate:
        _acquire(gate, True, 0)
        limit, used = memory_status()
        reserved = _unspent(directory, limit is not None)
        if limit is None:
            if reserved:
                raise TimeoutError("memory budget unavailable, waiting for the active check")
        else:
            capacity = limit - min(6 * GB, limit // 8)
            if need_bytes > capacity:
                if not allow_solo:
                    raise ValueError(f"check needs {need_bytes} bytes, available capacity is {capacity}")
                # Functional estimates are advisory. On a smaller machine, let a
                # lone check run with the live memory guard and reserve the host.
                if used >= capacity or any(directory.glob("slot-*")):
                    raise TimeoutError("waiting for a solo check")
            elif used + reserved + need_bytes > capacity:
                raise TimeoutError(f"memory busy ({used} used, {reserved} reserved, {need_bytes} requested)")
        slot = stack.enter_context(tempfile.NamedTemporaryFile(
            dir=directory, prefix=f"slot-{need_bytes}-", delete=False))
        stack.callback(Path(slot.name).unlink, missing_ok=True)
        _acquire(slot, True, 0)

    def started(pid):
        slot.write(str(pid).encode())
        slot.flush()

    return started


@contextmanager
def job_slot(path, need_bytes, timeout=300, stop=None, *, allow_solo=False):
    """Reserve a shared functional slot. Call the yielded function once with the child's PID."""
    path = default_lock() if path is None else Path(path)
    if not isinstance(need_bytes, int) or need_bytes <= 0:
        raise ValueError("a positive memory estimate is required")
    deadline = time.monotonic() + timeout
    while True:
        with ExitStack() as stack:
            try:
                stack.enter_context(activity_lock(path, timeout=0, stop=stop))
                started = _reserve(stack, path, need_bytes, allow_solo)
            except TimeoutError:
                if time.monotonic() >= deadline:
                    raise
            else:
                yield started
                return
        time.sleep(0.1)


@contextmanager
def cancel_on_signal():
    """Defer interruption until launched children are registered for cleanup."""
    cancelled = 0

    def cancel(signum, frame):
        nonlocal cancelled
        cancelled = signum

    previous = {s: signal.signal(s, cancel) for s in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)}
    try:
        yield lambda: cancelled
    finally:
        for s, handler in previous.items():
            signal.signal(s, handler)


@contextmanager
def child_process(command, **kwargs):
    """On early exit terminate this job's process group including nested test processes."""
    proc = subprocess.Popen(command, start_new_session=True, **kwargs)
    try:
        yield proc
    finally:
        if proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait(timeout=3)
            except (subprocess.TimeoutExpired, ProcessLookupError):
                pass
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()
