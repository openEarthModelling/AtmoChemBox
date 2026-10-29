"""MechBox Explorer configuration — plain module constants (no class).

Paths are derived from the repository root so the app works from any CWD.
Runtime knobs are env-overridable per the plan's Global Constraints:
``MECHBOX_POOL``, ``MECHBOX_LRU``, ``MECHBOX_WORKER_CMD`` (replaces the
whole command), and ``CMS_PROJECT`` (the ChemMechSim.jl project used by the
default worker command).  Values are read once at import time.
"""

import os
import shlex
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]

MECH_DIR = REPO_ROOT / "julia" / "mechanisms"
CROSSWALK_CSV = REPO_ROOT / "julia" / "species_crosswalk.csv"
XINIT_DEFAULTS_JSON = REPO_ROOT / "julia" / "xinit_defaults.json"
WORKER_SCRIPT = REPO_ROOT / "webapp" / "worker" / "worker.jl"
RUNS_DIR = REPO_ROOT / "webapp" / "runs"

CMS_PROJECT = Path(
    os.environ.get("CMS_PROJECT", "~/Project/20260529_ChemSim/ChemMechSim.jl")
).expanduser()

if "MECHBOX_WORKER_CMD" in os.environ:
    WORKER_CMD = shlex.split(os.environ["MECHBOX_WORKER_CMD"])
else:
    WORKER_CMD = ["julia", f"--project={CMS_PROJECT}", "--startup-file=no"]

POOL_SIZE = int(os.environ.get("MECHBOX_POOL", "2"))
LRU_CAP = int(os.environ.get("MECHBOX_LRU", "8"))
POLL_SECONDS = 2.0
