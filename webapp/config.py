"""MechBox Explorer configuration — plain module constants (no class).

Paths are derived from the repository root so the app works from any CWD.
Runtime knobs are env-overridable per the plan's Global Constraints:
``MECHBOX_POOL``, ``MECHBOX_LRU``, ``MECHBOX_WORKER_CMD`` (replaces the
whole command), and ``CMS_PROJECT`` (the ChemMechSim.jl project used by the
default worker command).  Values are read once at import time.

``POOL_SIZE``/``LRU_CAP`` defaults come from the Task-9 measurement gate:
env var > ``webapp/defaults/sizing.json`` ``suggest`` > literal ``{2, 8}``
(the last only when that file is absent or unparseable).
"""

import json
import os
import shlex
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

MECH_DIR = REPO_ROOT / "mechanisms"
CROSSWALK_CSV = REPO_ROOT / "julia_runner" / "data" / "species_crosswalk.csv"
XINIT_DEFAULTS_JSON = REPO_ROOT / "julia_runner" / "data" / "xinit_defaults.json"
WORKER_SCRIPT = REPO_ROOT / "webapp" / "worker" / "worker.jl"
RUNS_DIR = REPO_ROOT / "webapp" / "runs"

CMS_PROJECT = Path(
    os.environ.get("CMS_PROJECT", "~/Project/20260529_ChemSim/ChemMechSim.jl")
).expanduser()

if "MECHBOX_WORKER_CMD" in os.environ:
    WORKER_CMD = shlex.split(os.environ["MECHBOX_WORKER_CMD"])
else:
    WORKER_CMD = ["julia", f"--project={CMS_PROJECT}", "--startup-file=no"]

#: Task-9 sizing defaults, written by scripts/measure_lowering.py.
SIZING_JSON = REPO_ROOT / "webapp" / "defaults" / "sizing.json"

#: Pre-measurement literals — the fallback when sizing.json is unusable.
POOL_FALLBACK = 2
LRU_FALLBACK = 8


def sizing_suggest(path: Path = SIZING_JSON) -> tuple[int, int]:
    """``(pool_size, lru_cap)`` suggested by the sizing.json at ``path``.

    The literal fallback ``(POOL_FALLBACK, LRU_FALLBACK)`` when the file is
    absent, unparseable, or lacks a complete ``suggest`` block.
    """
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        suggest = data["suggest"]
        return int(suggest["pool_size"]), int(suggest["lru_cap"])
    except (OSError, ValueError, KeyError, TypeError):
        return POOL_FALLBACK, LRU_FALLBACK


_POOL_DEFAULT, _LRU_DEFAULT = sizing_suggest(SIZING_JSON)

#: Worker pool size / per-worker lowered-system LRU cap.  Override chain:
#: ``MECHBOX_POOL`` / ``MECHBOX_LRU`` env var > sizing.json ``suggest`` >
#: literal ``{2, 8}`` (no sizing.json).  Read once at import time.
POOL_SIZE = int(os.environ.get("MECHBOX_POOL", str(_POOL_DEFAULT)))
LRU_CAP = int(os.environ.get("MECHBOX_LRU", str(_LRU_DEFAULT)))
POLL_SECONDS = 2.0
