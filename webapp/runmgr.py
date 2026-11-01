"""RunManager — the orchestration core of MechBox Explorer.

Owns the run registry, the worker pool, and everything on disk under
``runs_dir``:

- ``runs/index.json`` — ``{"runs": [record-dict, ...]}``, rewritten (tmp
  file + ``os.replace``) on every status transition, so a restart can
  rebuild the registry and continue the per-day run-id sequence.
- ``runs/<run_id>/config.json`` — ``{"mech": ..., "scenario": <to_dict>}``,
  written once at launch; ``clone_config`` rebuilds a Scenario from it.
- ``runs/<run_id>/status.json`` — the record dict, rewritten on every
  transition.
- ``runs/<run_id>/box_states.csv`` — written by the worker.
- ``runs/<run_id>/worker.log`` — the worker's stderr/log (default factory).

``poll()`` is the single drive loop (the Panel app schedules it every
``POLL_SECONDS``): it dispatches queued runs onto idle workers, then drains
each busy worker's events.  Worker death is detected explicitly — a busy
worker whose ``alive`` is False is drained one last time (``read_event``
has no death sentinel, but events written before death remain readable),
and only a run with no terminal event is a failed run ("worker died"); the
dead worker's slot is respawned either way (Task 3 handoff).  Cancellation
of a running run kills the worker and respawns a replacement; an ``error``
event keeps the worker (the Julia loop continues reading after a run-level
error).
"""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Callable

import param

from webapp import config
from webapp.scenario import (
    Scenario,
    expand_xinit,
    load_crosswalk,
    load_xinit_defaults,
    mech_species,
)
from webapp.worker.protocol import WorkerProc, run_command

#: Statuses a run never leaves.
TERMINAL = frozenset({"done", "failed", "cancelled"})

#: Per-mechanism species lists (``mech_species`` is a full ruamel load of a
#: mechanism YAML — caching keeps preflight over all 32 mechs to one load
#: each per process).
_SPECIES_CACHE: dict[str, list[str]] = {}


def _now() -> str:
    return datetime.now().isoformat(timespec="seconds")


def mech_yaml_path(mech: str) -> Path | None:
    """Resolve ``mech`` to its family-subdir YAML (stems unique repo-wide)."""
    path = config.MECH_DIR / f"{mech}.yaml"
    if path.is_file():
        return path
    hits = sorted(config.MECH_DIR.glob(f"*/{mech}.yaml"))
    return hits[0] if len(hits) == 1 else None


def species_for(mech: str) -> list[str] | None:
    """Cached species list for ``mech``, or ``None`` when it has no YAML."""
    if mech not in _SPECIES_CACHE:
        path = mech_yaml_path(mech)
        if path is None:
            return None
        _SPECIES_CACHE[mech] = mech_species(path)
    return _SPECIES_CACHE[mech]


def default_worker_factory(run_dir: Path) -> WorkerProc:
    """The real-worker factory (controller ruling 1) — tests inject fakes.

    Not started: the manager calls ``start()`` when it puts the worker into
    a pool slot.
    """
    return WorkerProc(
        cmd=config.WORKER_CMD + [str(config.WORKER_SCRIPT)],
        log_path=run_dir / "worker.log",
        env={**os.environ, "MECHBOX_LRU": str(config.LRU_CAP)},
    )


def atomic_write_json(path: Path, obj: object) -> None:
    """Write ``obj`` as JSON via tmp file + ``os.replace`` (same dir)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp-{os.getpid()}")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)
        f.write("\n")
    os.replace(tmp, path)


@dataclass
class RunRecord:
    """Registry entry for one box run (persisted verbatim as a dict)."""

    run_id: str
    mech: str
    status: str  # queued | running | done | failed | cancelled
    error: str | None = None
    started_at: str | None = None  # ISO timestamps, set on transitions
    finished_at: str | None = None
    #: both relative to ``runs_dir`` so the UI can rebuild from the index
    csv_relpath: str = ""
    config_relpath: str = ""


@dataclass
class _Slot:
    """One pool position: a worker plus the run it is busy with."""

    proc: WorkerProc | None = None
    run_id: str | None = None
    log_dir: Path | None = None  # where this slot's worker logs
    #: mirror of THIS slot's worker-side LRU of lowered systems:
    #: mech -> peak RSS (GiB); insertion order is recency (Task 8)
    cache: dict[str, float] = field(default_factory=dict)


class RunManager(param.Parameterized):
    """Run registry + worker pool dispatch + persistence + recovery."""

    runs = param.List([])

    def __init__(
        self,
        runs_dir: Path,
        worker_factory: Callable[[], WorkerProc] | None = None,
        pool_size: int = 2,
    ):
        super().__init__()
        self.runs_dir = Path(runs_dir)
        self.runs_dir.mkdir(parents=True, exist_ok=True)
        self._worker_factory = worker_factory
        self.pool_size = pool_size
        self._pool = [_Slot() for _ in range(pool_size)]
        self._by_id: dict[str, RunRecord] = {}
        #: per-day high-water marks for id allocation (date prefix -> N)
        self._allocated: dict[str, int] = {}
        #: latest ``t_s / t_end_s`` fraction per run_id (in-memory only —
        #: what the runs drawer shows between transitions)
        self.progress: dict[str, float] = {}
        self._crosswalk: dict | None = None
        self._defaults: dict | None = None
        self._load_index()
        self.recover_orphans()

    # ------------------------------------------------------------ registry

    def next_run_id(self) -> str:
        """Allocate the next ``rYYYY-MM-DD.NNN`` id.

        Allocator semantics: every call returns a fresh id (derived from the
        registry, so a restarted manager continues the sequence; the
        in-memory high-water mark keeps consecutive calls from repeating).
        """
        prefix = f"r{datetime.now().strftime('%Y-%m-%d')}."
        highest = self._allocated.get(prefix, 0)
        for rec in self.runs:
            if rec.run_id.startswith(prefix):
                try:
                    highest = max(highest, int(rec.run_id[len(prefix):]))
                except ValueError:
                    continue
        self._allocated[prefix] = highest + 1
        return f"{prefix}{highest + 1:03d}"

    def launch_batch(self, scenario: Scenario, mechs: list[str]) -> list[str]:
        """Queue one run per mechanism; returns the new run_ids in order."""
        ids: list[str] = []
        for mech in mechs:
            run_id = self.next_run_id()
            run_dir = self.runs_dir / run_id
            run_dir.mkdir(parents=True, exist_ok=True)
            atomic_write_json(
                run_dir / "config.json",
                {"mech": mech, "scenario": scenario.to_dict()},
            )
            rec = RunRecord(
                run_id=run_id,
                mech=mech,
                status="queued",
                csv_relpath=f"{run_id}/box_states.csv",
                config_relpath=f"{run_id}/config.json",
            )
            self.runs.append(rec)
            self._by_id[run_id] = rec
            self._transition(rec, "queued")
            ids.append(run_id)
        return ids

    def cancel(self, run_id: str) -> bool:
        """Cancel a queued or running run; ``False`` if not cancellable."""
        rec = self._by_id.get(run_id)
        if rec is None or rec.status in TERMINAL:
            return False
        if rec.status == "running":
            for slot in self._pool:
                if slot.run_id == run_id:
                    self._kill_slot_worker(slot)
                    break
        self._transition(rec, "cancelled")
        return True

    def clone_config(self, run_id: str) -> Scenario:
        """Rebuild the launch Scenario of a run from its ``config.json``."""
        rec = self._by_id[run_id]  # KeyError for an unknown run
        payload = json.loads(
            (self.runs_dir / rec.config_relpath).read_text(encoding="utf-8")
        )
        return Scenario.from_dict(payload["scenario"])

    # ------------------------------------------------------------- driving

    def poll(self) -> None:
        """One drive tick: dispatch queued runs, then collect worker events."""
        self._dispatch_queued()
        self._collect_events()

    def _dispatch_queued(self) -> None:
        for slot in self._pool:
            if slot.run_id is not None:
                continue
            rec = next((r for r in self.runs if r.status == "queued"), None)
            if rec is None:
                return
            run_dir = self.runs_dir / rec.run_id
            if slot.proc is None or not slot.proc.alive:
                if slot.proc is not None:
                    slot.proc.kill()  # idempotent cleanup of a dead worker
                slot.proc = self._new_worker(run_dir)
                slot.log_dir = run_dir
                slot.proc.start()
                slot.cache.clear()  # the replacement worker starts cold
            cmd = self._build_command(rec, run_dir)
            if cmd is None:
                self._transition(rec, "failed", f"unknown mechanism {rec.mech}")
                continue
            try:
                if not slot.proc.alive:  # handoff: check before every send
                    raise BrokenPipeError("worker not alive at dispatch")
                slot.proc.send(cmd)
            except (ValueError, BrokenPipeError, OSError):
                # handoff: any send failure is worker death
                self._transition(rec, "failed", "worker died")
                self._kill_slot_worker(slot)
                continue
            slot.run_id = rec.run_id
            slot.log_dir = run_dir
            self._transition(rec, "running")

    def _collect_events(self) -> None:
        for slot in self._pool:
            if slot.run_id is None:
                if slot.proc is not None and not slot.proc.alive:
                    slot.proc.kill()
                    slot.proc = None  # recreated lazily at the next dispatch
                    slot.cache.clear()  # its replacement starts cold
                continue
            proc = slot.proc
            # Drain queued events first — also for a dead worker: events it
            # wrote before dying remain readable (read_event has no death
            # sentinel), so a queued terminal event wins over "worker died".
            while True:
                ev = proc.read_event(timeout=0.05)
                if ev is None:
                    break
                self._handle_event(slot, ev)
                if slot.run_id is None:  # terminal event ended the run
                    break
            if proc.alive:
                continue
            # Dead worker (ruling 2): only a run with no terminal event —
            # none was queued — fails.  This is also the post-cancel()
            # state, where the run is already terminal.
            if slot.run_id is not None:
                rec = self._by_id.get(slot.run_id)
                if rec is not None and rec.status == "running":
                    self._transition(rec, "failed", "worker died")
                slot.run_id = None
            self._kill_slot_worker(slot)  # cleanup + immediate respawn

    def _handle_event(self, slot: _Slot, ev) -> None:
        rec = self._by_id.get(slot.run_id or "")
        rid = slot.run_id or ""
        fields = getattr(ev, "fields", {})
        etype = getattr(ev, "type", "")
        if etype == "progress":
            if fields.get("run_id") == rid:
                t_end = fields.get("t_end_s") or 0.0
                t_s = fields.get("t_s") or 0.0
                self.progress[rid] = min(t_s / t_end, 1.0) if t_end else 0.0
        elif etype == "done":
            if fields.get("run_id") == rid and rec is not None and rec.status == "running":
                self.progress[rid] = 1.0
                self._transition(rec, "done")
                slot.run_id = None
        elif etype == "error":
            if fields.get("run_id") == rid and rec is not None and rec.status == "running":
                self._transition(rec, "failed", str(fields.get("message", "worker error")))
                slot.run_id = None
        elif etype == "lowered":
            self._note_lowered(slot, fields)
        # ready / stale-run events are informational — ignored

    def _note_lowered(self, slot: _Slot, fields: dict) -> None:
        """Mirror a worker ``lowered`` event into the slot's LRU snapshot.

        The worker keeps its own Dict+age-vector LRU (hit refreshes recency,
        oldest evicted beyond ``MECHBOX_LRU``); this Python-side mirror lets
        the UI health chip report real cache numbers without touching worker
        internals.  Peak RSS is kept across re-lowers of the same mech (the
        worker reports the per-lower ``Sys.maxrss``, which can dip).
        """
        mech = fields.get("mech")
        if not isinstance(mech, str) or not mech:
            return
        try:
            rss = float(fields.get("rss_gib") or 0.0)
        except (TypeError, ValueError):
            return
        cache = slot.cache
        rss = max(rss, cache.get(mech, 0.0))
        cache.pop(mech, None)  # refresh recency, exactly like a worker hit
        cache[mech] = rss
        while len(cache) > config.LRU_CAP:
            cache.pop(next(iter(cache)))  # evict the least-recently-used

    def cache_info(self) -> list[dict[str, float]]:
        """Per-slot snapshot of each worker's lowered-system LRU.

        One ``{mech: peak_rss_gib}`` dict per pool slot (insertion order is
        recency); a slot whose worker was replaced reports an empty dict —
        a fresh worker starts with a cold cache.
        """
        return [dict(slot.cache) for slot in self._pool]

    # ---------------------------------------------------------- recovery

    def recover_orphans(self) -> None:
        """Reconcile the loaded registry with reality after a restart.

        A ``done`` run whose CSV is missing becomes ``failed`` with the
        reason in ``error``; ``running``/``queued`` runs (their worker and
        in-memory queue died with the previous session) become ``failed``.
        Writes only when something actually changed.
        """
        changed = False
        for rec in self.runs:
            if rec.status in ("queued", "running"):
                rec.error = "recovered: interrupted by restart"
                rec.status = "failed"
                rec.finished_at = _now()
                atomic_write_json(
                    self.runs_dir / rec.run_id / "status.json", asdict(rec)
                )
                changed = True
            elif rec.status == "done":
                if not (self.runs_dir / rec.csv_relpath).is_file():
                    rec.status = "failed"
                    rec.error = f"recovered: CSV missing ({rec.csv_relpath})"
                    rec.finished_at = _now()
                    atomic_write_json(
                        self.runs_dir / rec.run_id / "status.json", asdict(rec)
                    )
                    changed = True
        if changed:
            self._write_index()
            self._touch()

    # ---------------------------------------------------------- preflight

    def preflight_warnings(self, scenario: Scenario, mechs: list[str]) -> list[str]:
        """Per-mech ``expand_xinit`` warnings for the UI's launch banner.

        Reads the real crosswalk / defaults / species lists; writes nothing.
        """
        warnings: list[str] = []
        defaults = self._xinit_defaults()
        for mech in mechs:
            species = species_for(mech)
            if species is None or mech not in defaults:
                warnings.append(
                    f"{mech}: unknown mechanism (no species YAML or X_INIT defaults)"
                )
                continue
            _, mech_warnings = expand_xinit(
                scenario, mech, self._crosswalk_or_load(), species, defaults
            )
            warnings.extend(mech_warnings)
        return warnings

    # ---------------------------------------------------------- internals

    def _transition(self, rec: RunRecord, status: str, error: str | None = None) -> None:
        rec.status = status
        rec.error = error
        if status == "running":
            rec.started_at = _now()
        elif status in TERMINAL:
            rec.finished_at = _now()
        atomic_write_json(self.runs_dir / rec.run_id / "status.json", asdict(rec))
        self._write_index()
        self._touch()

    def _touch(self) -> None:
        """Re-emit ``runs`` so param watchers see the mutation."""
        self.runs = list(self.runs)

    def _write_index(self) -> None:
        atomic_write_json(self.runs_dir / "index.json", {"runs": [asdict(r) for r in self.runs]})

    def _new_worker(self, run_dir: Path) -> WorkerProc:
        if self._worker_factory is not None:
            return self._worker_factory()
        return default_worker_factory(run_dir)

    def _kill_slot_worker(self, slot: _Slot) -> None:
        """Kill a slot's worker (idempotent), free the slot, respawn fresh."""
        if slot.proc is not None:
            slot.proc.kill()
        slot.run_id = None
        slot.cache.clear()  # the respawned worker starts with a cold cache
        slot.proc = self._new_worker(slot.log_dir or self.runs_dir)
        slot.proc.start()

    def _build_command(self, rec: RunRecord, run_dir: Path) -> dict | None:
        try:
            payload = json.loads(
                (run_dir / "config.json").read_text(encoding="utf-8")
            )
        except (OSError, json.JSONDecodeError):
            return None
        scenario = Scenario.from_dict(payload["scenario"])
        species = species_for(rec.mech)
        defaults = self._xinit_defaults()
        if species is None or rec.mech not in defaults:
            return None
        xinit, _ = expand_xinit(
            scenario, rec.mech, self._crosswalk_or_load(), species, defaults
        )
        return run_command(rec.run_id, rec.mech, scenario, xinit, run_dir / "box_states.csv")

    def _crosswalk_or_load(self) -> dict:
        if self._crosswalk is None:
            self._crosswalk = load_crosswalk()
        return self._crosswalk

    def _xinit_defaults(self) -> dict:
        if self._defaults is None:
            self._defaults = load_xinit_defaults()
        return self._defaults

    def _load_index(self) -> None:
        """Load ``index.json``; quarantine it (rename) when corrupt."""
        path = self.runs_dir / "index.json"
        if not path.is_file():
            return
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            entries = data["runs"]
            if not isinstance(data, dict) or not isinstance(entries, list):
                raise ValueError("index is not {'runs': [...]}")
        except (json.JSONDecodeError, KeyError, TypeError, ValueError, OSError):
            stamp = datetime.now().strftime("%Y%m%dT%H%M%S")
            quarantine = path.with_name(f"index.json.corrupt-{stamp}-{os.getpid()}")
            os.replace(path, quarantine)
            self._write_index()  # fresh empty index in its place
            return
        for entry in entries:
            if not isinstance(entry, dict) or not entry.get("run_id"):
                continue  # drop unrecognizable entries, keep the rest
            rec = RunRecord(
                run_id=str(entry["run_id"]),
                mech=str(entry.get("mech", "")),
                status=str(entry.get("status", "failed")),
                error=entry.get("error"),
                started_at=entry.get("started_at"),
                finished_at=entry.get("finished_at"),
                csv_relpath=str(entry.get("csv_relpath", "")),
                config_relpath=str(entry.get("config_relpath", "")),
            )
            self.runs.append(rec)
            self._by_id[rec.run_id] = rec
