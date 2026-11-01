# MechBox Explorer webapp

Single-page local web UI for multi-mechanism box simulation over the 32
converted mechanism YAMLs in `mechanisms/<family>/` (recursive scan; stems unique repo-wide). Python (Panel) orchestrates;
Julia (ChemMechSim.jl via the persistent worker in `webapp/worker/`) solves.
Layout, modules and design decisions: see the plan and spec under
`docs/superpowers/` (worktree-local copies) and the module docstrings.

## Serve

```bash
panel serve webapp/app.py --show
```

The module-level `app` in `webapp/app.py` builds a real `RunManager` over
`webapp/runs/` (creating it if needed; constructing the manager marks
interrupted `running`/`queued` runs from a previous session as `failed` —
finished runs stay readable from disk).

First launch: `webapp/runs/` starts empty; select mechanisms (family-grouped,
searchable), edit conditions and the X_INIT concept table (ppb), then press
Launch. Background runs appear in the bottom drawer; send a finished run to a
visualization card with `→ card`.

## Configuration (environment variables)

| Variable | Default | Meaning |
|---|---|---|
| `MECHBOX_POOL` | sizing.json `suggest` (fallback `2`) | Worker pool size (parallel runs) |
| `MECHBOX_LRU` | sizing.json `suggest` (fallback `8`) | Lowered-system LRU cap per worker (also injected into the worker) |
| `MECHBOX_WORKER_CMD` | `julia --project=<CMS_PROJECT> --startup-file=no` | Replaces the *whole* worker launch command (worker script path is appended) |
| `CMS_PROJECT` | `~/Project/20260529_ChemSim/ChemMechSim.jl` | ChemMechSim.jl project used by the default worker command |

Memory guidance: each lowered mechanism costs ~1.4 GiB peak RSS, so pool x LRU
roughly bounds worker memory; the measurement gate (Task 9) calibrates both —
see `scripts/measure_lowering.py` and the runbook below. Env vars beat the
`sizing.json` suggestion; the literals `{2, 8}` apply only when that file is
absent or unparseable.

### srun wrapper example (shared host)

The worker command is configurable precisely so an `srun` prefix can be added
without code changes (always pass an explicit `--mem` on this cluster):

```bash
export CMS_PROJECT=~/Project/20260529_ChemSim/ChemMechSim.jl
export MECHBOX_WORKER_CMD="srun -c 2 --mem=8G --quiet julia --project=$CMS_PROJECT --startup-file=no"
panel serve webapp/app.py --show
```

The JSONL worker protocol rides srun's stdio pipes unchanged.

## Limitations

- **Cold start looks like a stall.** A fresh worker takes 1–3 min to reach
  `ready` and the first lowering of each mechanism adds tens of seconds;
  during that window the drawer shows the run as "running 0%" — it is
  working, not hung.
- **The theme toggle reloads the session.** It is Panel's native header
  switch, so sidebar selections, cards, and species picks reset to their
  defaults.
- **Two themed sessions share one palette.** The card palette is a
  module-global swap, so a dark and a light session open at the same time
  both render with the last-built palette.
- **ppb conversion uses each run's own temperature** (ideal gas at 101325 Pa)
  — runs at different temperatures convert with their own air concentration.

## Tests

- Default loop (excludes the multi-minute real-Julia tests, per `pytest.ini`):
  `pytest tests/`
- Slow loop (real Julia worker end-to-end): `pytest -m slow`
- Everything: `pytest -m "" tests/`

## Runbook: sizing sweep (Task 9)

Pool/LRU defaults are set by the measurement gate, not by hand. Run the full
32-mechanism lowering sweep and regenerate `webapp/defaults/sizing.json`:

```bash
srun -c 2 --mem=8G python scripts/measure_lowering.py   # full sweep; see its --mechs flag for subsets
```

Details: Task 9 in `docs/superpowers/plans/2026-10-29-mechbox-explorer.md`
(worktree-local copy; the canonical copy lives in the main checkout).
