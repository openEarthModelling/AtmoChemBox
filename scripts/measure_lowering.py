#!/usr/bin/env python3
"""Lowering measurement gate: per-mechanism lowering cost -> sizing defaults.

Drives ONE persistent Julia worker (``webapp/worker/worker.jl``) over the
JSONL protocol, lowering every requested mechanism sequentially with
``MECHBOX_LRU=40`` in the child so nothing evicts mid-sweep.  Each
``lowered`` event contributes ``seconds`` (cold ``load_and_lower`` wall
time) and ``rss_gib`` (peak process RSS at lower time — the Sys.maxrss
convention, see worker.jl); :func:`summarize` turns the event list into
``webapp/defaults/sizing.json``:

    {"mechs": {<mech>: {"seconds": .., "rss_gib": ..}, ...},
     "max_rss_gib": ..,
     "suggest": {"pool_size": .., "lru_cap": ..},
     "generated": "<iso date>"}

Suggestion policy (see :func:`summarize`): ``pool_size`` stays at the floor
of 2 — parallel workers multiply memory, so raising the pool is a user
choice via ``MECHBOX_POOL`` — and ``lru_cap`` is the largest cap keeping
``pool * cap * max_rss <= 16 GiB`` (worst case: every cached slot holds a
copy of the largest measured mechanism).

Cluster policy (shared host — always an explicit ``--mem``): the Task-9
subset sweep and the README runbook's full 32-mech sweep:

    srun -c 2 --mem=8G python scripts/measure_lowering.py --mechs cbm4,racm,crimech
    srun -c 2 --mem=8G python scripts/measure_lowering.py

Cold start is ~1-3 min before the first ``ready``; each cold lower takes
~30-200 s, so the full sweep runs tens of minutes.  The worker log defaults
to the temp dir (never ``webapp/runs/`` — that tree is run artifacts only,
and it is not committed).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import time
from datetime import datetime
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "..")
sys.path.insert(0, REPO)  # webapp package when run as a script

from webapp import config  # noqa: E402
from webapp.worker.protocol import WorkerProc  # noqa: E402

#: Child LRU cap for the sweep: above the 32-mechanism count so no cached
#: box is evicted mid-measurement.  Each mech is lowered exactly once, so
#: this only keeps the cap out of the way; per-mech ``rss_gib`` still
#: reports the process peak at THAT lower's time (later mechs stack on top
#: of earlier ones — the growth is visible across the sweep).
SWEEP_LRU = "40"

READY_TIMEOUT = 420.0  # cold start (julia + preload + GeosRates/BoxCore): 1-3 min
LOWER_TIMEOUT = 900.0  # one cold lower: 30-200 s typical, headroom for the big mechs

#: Sizing budget: pool_size * lru_cap * max_rss_gib must stay within this.
BUDGET_GIB = 16.0
#: Pool floor — also the suggested value (see module docstring).
POOL_FLOOR = 2
#: lru_cap clamps: at least one cached box, and never more slots than the
#: 32 distinct mechanisms that exist (more would cache nothing new).
LRU_FLOOR = 1
LRU_CEILING = 32
#: Pre-measurement defaults, returned for an empty event list (and mirrored
#: by webapp.config's literal fallback when sizing.json is absent).
DEFAULT_SUGGEST = {"pool_size": POOL_FLOOR, "lru_cap": 8}


class MeasureError(Exception):
    """The sweep failed: worker died, errored, or never answered in time."""


def summarize(events: list[dict]) -> dict:
    """Turn ``lowered`` events into the sizing.json body (minus ``generated``).

    ``events`` are ``lowered``-event field dicts (``mech``, ``seconds``,
    ``rss_gib``, ``cached`` — a ``type`` key is tolerated and checked).  The
    FIRST event per mechanism wins, i.e. the cold lower; a later cached
    re-lower (``seconds == 0``) never overwrites it.  Returns::

        {"mechs": {<mech>: {"seconds": .., "rss_gib": ..}},
         "max_rss_gib": ..,
         "suggest": {"pool_size": POOL_FLOOR, "lru_cap": ..}}

    where ``lru_cap = clamp(BUDGET_GIB // (POOL_FLOOR * max_rss_gib), 1, 32)``
    and empty input yields the ``{2, 8}`` defaults.  Pure: no I/O, no clock.
    """
    mechs: dict[str, dict] = {}
    for event in events:
        if event.get("type", "lowered") != "lowered":
            continue
        mech = event.get("mech")
        if not isinstance(mech, str) or not mech or mech in mechs:
            continue
        mechs[mech] = {
            "seconds": float(event.get("seconds", 0.0)),
            "rss_gib": float(event.get("rss_gib", 0.0)),
        }
    if not mechs:
        return {"mechs": {}, "max_rss_gib": 0.0, "suggest": dict(DEFAULT_SUGGEST)}
    max_rss = max(m["rss_gib"] for m in mechs.values())
    if max_rss > 0.0:
        lru_cap = int(BUDGET_GIB // (POOL_FLOOR * max_rss))
    else:
        lru_cap = LRU_CEILING  # degenerate measurements; clamp does the rest
    lru_cap = max(LRU_FLOOR, min(LRU_CEILING, lru_cap))
    return {
        "mechs": mechs,
        "max_rss_gib": max_rss,
        "suggest": {"pool_size": POOL_FLOOR, "lru_cap": lru_cap},
    }


def _log_tail(path: Path, n: int = 25) -> str:
    """Last ``n`` lines of the worker log, for failure messages."""
    try:
        lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return "<no worker log>"
    return "\n".join(lines[-n:])


def _await_event(proc: WorkerProc, pred, timeout: float, what: str):
    """Next event matching ``pred``; ``MeasureError`` on timeout, worker
    death, or an ``error`` event.  ``read_event`` has no death sentinel, so
    the loop always uses a finite timeout and checks ``.alive``; events the
    reader thread queued before death are drained and checked too."""
    deadline = time.monotonic() + timeout
    while True:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            break
        event = proc.read_event(timeout=min(2.0, remaining))
        if event is not None:
            if pred(event):
                return event
            if event.type == "error":
                raise MeasureError(
                    f"{what}: worker error: {event.fields.get('message', '?')}"
                )
        elif not proc.alive:
            while True:  # drain what was queued before death
                event = proc.read_event(timeout=0.2)
                if event is None:
                    break
                if pred(event):
                    return event
            break
    raise MeasureError(
        f"timed out or worker died waiting for {what} after {timeout:.0f}s "
        f"(alive={proc.alive})\nworker log tail:\n{_log_tail(proc.log_path)}"
    )


def resolve_mechs(spec: str | None) -> list[str]:
    """Mechanism names from ``spec`` (comma list) or all from MECH_DIR
    (family subdirs, recursive).

    ``SystemExit`` (non-zero) when a name has no converted YAML — better to
    refuse the sweep than to measure a subset silently.
    """
    yaml_by_name = {p.stem: p for p in config.MECH_DIR.rglob("*.yaml")}
    if spec:
        names = [name.strip() for name in spec.split(",") if name.strip()]
    else:
        names = sorted(yaml_by_name)
    names = list(dict.fromkeys(names))  # dedupe, keep order (re-lowers are warm)
    missing = [n for n in names if n not in yaml_by_name]
    if missing:
        raise SystemExit(
            f"no converted mechanism YAML for: {', '.join(missing)} "
            f"(looked in {config.MECH_DIR}/<family>/)"
        )
    if not names:
        raise SystemExit("no mechanisms selected")
    return names


def sweep(
    mechs: list[str],
    log_path: str,
    ready_timeout: float = READY_TIMEOUT,
    lower_timeout: float = LOWER_TIMEOUT,
) -> list[dict]:
    """Lower every mech through one worker sequentially; return field dicts."""
    proc = WorkerProc(
        config.WORKER_CMD + [str(config.WORKER_SCRIPT)],
        Path(log_path),
        env={**os.environ, "MECHBOX_LRU": SWEEP_LRU},
    )
    proc.start()
    events: list[dict] = []
    try:
        _await_event(proc, lambda e: e.type == "ready", ready_timeout, "startup ready")
        print(f"worker ready (log: {log_path})", flush=True)
        for mech in mechs:
            started = time.monotonic()
            proc.send({"op": "lower", "mech": mech})
            event = _await_event(
                proc,
                lambda e: e.type == "lowered" and e.fields.get("mech") == mech,
                lower_timeout,
                f"lowered {mech}",
            )
            fields = event.fields
            events.append(fields)
            print(
                f"lowered {mech}: {fields['seconds']:.1f} s cold, "
                f"peak rss {fields['rss_gib']:.2f} GiB "
                f"(waited {time.monotonic() - started:.1f} s)",
                flush=True,
            )
    finally:
        proc.kill()
    return events


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Measure per-mechanism lowering cost; write sizing.json.",
        epilog=(
            "Cluster policy: run under srun with an explicit --mem, e.g.\n"
            "  srun -c 2 --mem=8G python scripts/measure_lowering.py "
            "--mechs cbm4,racm,crimech"
        ),
    )
    parser.add_argument(
        "--mechs",
        help="comma-separated mechanism subset (default: all in mechanisms/<family>/)",
    )
    parser.add_argument(
        "--out",
        default=str(config.REPO_ROOT / "webapp" / "defaults" / "sizing.json"),
        help="output sizing.json path (default: %(default)s)",
    )
    parser.add_argument(
        "--log",
        default=os.path.join(tempfile.gettempdir(), "mechbox-measure-lowering.log"),
        help="worker log path, OUTSIDE webapp/runs/ (default: %(default)s)",
    )
    parser.add_argument(
        "--ready-timeout", type=float, default=READY_TIMEOUT,
        help="seconds to wait for the worker's first ready (default: %(default)s)",
    )
    parser.add_argument(
        "--lower-timeout", type=float, default=LOWER_TIMEOUT,
        help="seconds per cold lower (default: %(default)s)",
    )
    args = parser.parse_args(argv)

    mechs = resolve_mechs(args.mechs)
    out_path = Path(args.out)
    print(f"measuring {len(mechs)} mechanism(s) through one worker: {', '.join(mechs)}")
    try:
        events = sweep(mechs, args.log, args.ready_timeout, args.lower_timeout)
    except MeasureError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    sizing = summarize(events)
    sizing["generated"] = datetime.now().isoformat(timespec="seconds")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_name(f"{out_path.name}.tmp-{os.getpid()}")
    tmp.write_text(json.dumps(sizing, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, out_path)

    suggest = sizing["suggest"]
    footprint = suggest["pool_size"] * suggest["lru_cap"] * sizing["max_rss_gib"]
    print(
        f"max_rss_gib {sizing['max_rss_gib']:.2f} -> suggest "
        f"pool_size={suggest['pool_size']} lru_cap={suggest['lru_cap']} "
        f"({suggest['pool_size']}*{suggest['lru_cap']}*{sizing['max_rss_gib']:.2f} "
        f"= {footprint:.2f} GiB <= {BUDGET_GIB:.0f} GiB)"
    )
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
