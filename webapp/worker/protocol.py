"""MechBox worker protocol — the Python (client) side of the JSONL stdio link.

The RunManager (Task 4) drives a persistent Julia worker over two pipes.
Commands flow Python -> Julia as single-line JSON built with
:func:`webapp.jsonflat.dumps`: every float carries a mandatory decimal dot so
the worker's ``YAML.load`` (YAML 1.1) reads it as a number, not a string.
Events flow Julia -> Python as standard JSON lines parsed with
:func:`json.loads` — no dot constraint on this direction.

Wire events (``type`` plus payload fields):

- ``ready{pid}``
- ``lowered{mech, seconds, rss_gib, cached}``
- ``progress{run_id, t_s, t_end_s}``
- ``done{run_id, rows, seconds}``
- ``error{run_id, message}``

:class:`WorkerProc` wraps the subprocess: a daemon reader thread turns
parseable stdout lines into :class:`Event` objects on a queue, unparsable
junk lines are written to the log instead of raised, and the child's stderr
is appended to ``log_path``.
"""

from __future__ import annotations

import json
import queue
import subprocess
import threading
from dataclasses import dataclass
from pathlib import Path

from webapp.jsonflat import dumps
from webapp.scenario import Scenario


class ProtocolError(Exception):
    """A worker stdout line is not a valid event (bad JSON, no string "type")."""


@dataclass
class Event:
    """One worker event: the wire ``type`` plus its payload fields."""

    type: str
    fields: dict


def parse_event(line: str) -> Event:
    """Parse one worker stdout line into an :class:`Event`.

    ``fields`` carries every key of the JSON object except ``type``.  Raises
    :class:`ProtocolError` when the line is not valid JSON, is not a JSON
    object, or has no string ``"type"`` field.
    """
    try:
        obj = json.loads(line)
    except json.JSONDecodeError as exc:
        raise ProtocolError(f"not valid JSON: {line!r}") from exc
    if not isinstance(obj, dict):
        raise ProtocolError(f"event is not a JSON object: {line!r}")
    etype = obj.get("type")
    if not isinstance(etype, str):
        raise ProtocolError(f'no string "type" field: {line!r}')
    return Event(type=etype, fields={k: v for k, v in obj.items() if k != "type"})


def run_command(
    run_id: str,
    mech: str,
    scenario: Scenario,
    xinit: dict[str, float],
    csv_out: Path,
) -> dict:
    """Build the ``op=run`` command dict for one mechanism box run.

    ``mode`` is the scenario's photolysis mode; ``csv_out`` becomes a string
    (jsonflat cannot serialize a Path); ``xinit`` is the expanded per-mechanism
    species -> mole-fraction dict, passed through verbatim.
    """
    return {
        "op": "run",
        "run_id": run_id,
        "mech": mech,
        "days": scenario.days,
        "temperature_k": scenario.temperature_k,
        "solver": scenario.solver,
        "mode": scenario.photolysis_mode,
        "j_scale": scenario.j_scale,
        "csv_out": str(csv_out),
        "xinit": xinit,
    }


class WorkerProc:
    """A persistent worker subprocess speaking the JSONL protocol.

    ``start()`` launches ``cmd`` with stdin/stdout pipes and stderr appended
    to ``log_path``.  ``env``, when given, is passed to
    :class:`subprocess.Popen` verbatim — the caller is responsible for
    merging it over ``os.environ`` (the default worker factory uses this to
    inject ``MECHBOX_LRU`` into the child).  ``read_event`` pops events the
    daemon reader thread queued; ``kill()`` shuts the worker down (EOF on
    stdin first so a well-behaved worker exits cleanly, then SIGKILL if it
    lingers).
    """

    def __init__(
        self,
        cmd: list[str],
        log_path: Path,
        env: dict[str, str] | None = None,
    ):
        self.cmd = list(cmd)
        self.log_path = Path(log_path)
        self.env = env
        self.proc: subprocess.Popen | None = None
        self._events: queue.Queue = queue.Queue()
        self._thread: threading.Thread | None = None
        self._log_file = None

    @property
    def alive(self) -> bool:
        """True while the subprocess has not exited."""
        return self.proc is not None and self.proc.poll() is None

    def start(self) -> None:
        """Launch the worker and its reader thread."""
        if self.proc is not None:
            raise RuntimeError("WorkerProc already started")
        self._log_file = open(self.log_path, "a", encoding="utf-8", buffering=1)
        self._log(f"start: {' '.join(self.cmd)}")
        self.proc = subprocess.Popen(
            self.cmd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=self._log_file,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=self.env,
        )
        self._thread = threading.Thread(
            target=self._read_loop, name=f"worker-reader:{self.cmd[0]}", daemon=True
        )
        self._thread.start()

    def send(self, cmd: dict) -> None:
        """Write one command line (jsonflat format) to the worker's stdin."""
        if self.proc is None or self.proc.stdin is None:
            raise RuntimeError("WorkerProc not started")
        self.proc.stdin.write(dumps(cmd) + "\n")
        self.proc.stdin.flush()

    def read_event(self, timeout: float | None = None) -> Event | None:
        """Pop the next event, or ``None`` if none arrives within ``timeout``."""
        try:
            return self._events.get(timeout=timeout)
        except queue.Empty:
            return None

    def kill(self) -> None:
        """Shut the worker down: EOF on stdin, then SIGKILL if it lingers."""
        if self.proc is not None:
            if self.proc.stdin is not None:
                try:
                    self.proc.stdin.close()
                except OSError:
                    pass
            if self._thread is not None:
                self._thread.join(timeout=2.0)
            if self.proc.poll() is None:
                self.proc.kill()
            if self._thread is not None:
                self._thread.join(timeout=5.0)
            try:
                self.proc.wait(timeout=5.0)
            except subprocess.TimeoutExpired:
                pass
            if self.proc.stdout is not None:
                try:
                    self.proc.stdout.close()
                except OSError:
                    pass
        if self._log_file is not None:
            self._log("worker exited")
            self._log_file.close()

    # -- internals ---------------------------------------------------------

    def _read_loop(self) -> None:
        """Reader thread body: stdout lines -> events (junk -> log)."""
        for line in self.proc.stdout:
            stripped = line.strip()
            if not stripped:
                continue
            try:
                event = parse_event(stripped)
            except ProtocolError as exc:
                self._log(f"junk line: {stripped!r} ({exc})")
                continue
            self._events.put(event)

    def _log(self, text: str) -> None:
        f = self._log_file
        if f is None or f.closed:
            return
        try:
            f.write(text + "\n")
            f.flush()
        except (OSError, ValueError):
            pass  # raced with kill() closing the log — drop the line
