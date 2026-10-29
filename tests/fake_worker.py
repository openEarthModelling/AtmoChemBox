"""Fake MechBox worker — a Python stand-in for the Julia worker.jl.

Speaks the same JSONL stdio protocol with none of the Julia: reads command
lines on stdin, emits event lines on stdout (every line flushed), exits
cleanly on EOF.

Commands:
- ``{"op": "ping"}``         -> ``ready`` event carrying this process's pid
- ``{"op": "run", ...}``     -> ``lowered``, two ``progress``, ``done`` with
  ``rows = 577``.  The ``done`` event additionally echoes the received
  ``xinit`` dict verbatim (a harness-only field, beyond the wire spec) so
  protocol tests can assert that the send -> parse round trip preserves
  species keys such as ``"NO"``.
- anything unparsable, non-object, or with an unknown op -> ``error``.
"""

import json
import os
import sys


def emit(event: dict) -> None:
    print(json.dumps(event), flush=True)


def handle_run(cmd: dict) -> None:
    run_id = cmd.get("run_id", "")
    t_end = float(cmd.get("days", 4.0)) * 86400.0
    emit(
        {
            "type": "lowered",
            "mech": cmd.get("mech", ""),
            "seconds": 0.42,
            "rss_gib": 1.3,
            "cached": False,
        }
    )
    emit({"type": "progress", "run_id": run_id, "t_s": 0.0, "t_end_s": t_end})
    emit({"type": "progress", "run_id": run_id, "t_s": t_end / 2.0, "t_end_s": t_end})
    emit(
        {
            "type": "done",
            "run_id": run_id,
            "rows": 577,
            "seconds": 3.1,
            "xinit": cmd.get("xinit", {}),
        }
    )


def handle_line(line: str) -> None:
    try:
        cmd = json.loads(line)
        if not isinstance(cmd, dict):
            raise ValueError("command is not a JSON object")
    except (json.JSONDecodeError, ValueError) as exc:
        emit({"type": "error", "run_id": "", "message": f"malformed command: {exc}"})
        return

    op = cmd.get("op")
    if op == "ping":
        emit({"type": "ready", "pid": os.getpid()})
    elif op == "run":
        handle_run(cmd)
    else:
        emit(
            {
                "type": "error",
                "run_id": cmd.get("run_id", ""),
                "message": f"unknown op: {op!r}",
            }
        )


def main() -> int:
    for line in sys.stdin:
        stripped = line.strip()
        if stripped:
            handle_line(stripped)
    return 0  # EOF on stdin: exit cleanly


if __name__ == "__main__":
    sys.exit(main())
