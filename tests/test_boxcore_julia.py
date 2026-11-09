"""Slow fidelity test: julia_runner/src/BoxCore.jl reproduces the frozen cbm4 diurnal CSV.

Task 5 extracted the wrf_box.jl driver core into BoxCore (shared with Task 6's
persistent worker).  The acceptance bar is fidelity against the frozen driver
output: tests/julia/boxcore_fidelity.jl solves cbm4 diurnal days=0.5 through
BoxCore alone (WRF-family handlers only — no GEOS include, the independence
proof), and this test compares the CSV
against the frozen reference.  The harness deliberately feeds the DRIVER's
X_INIT literals, NOT julia_runner/data/xinit_defaults.json — the JSON extractions sit
<= 1 ulp off the literals and amplify far past the 1e-9 bar through the stiff
diurnal solve (the inline note at the comparison says why); do not "fix" the
harness to use the JSON.  The JSON path itself is covered by the
artifact-roundtrip test in the default loop (tests/test_extract_xinit.py).

The reference lives in the MAIN checkout only (julia_runner/output/ is untracked,
frozen committed figure data — read-only comparison is its one permitted use).
From a worktree the main root is the dirname of `git rev-parse
--git-common-dir`.  If the file is absent the test SKIPS naming the path.
"""

import os
import shlex
import subprocess

import numpy as np
import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CMS_PROJECT = os.path.expanduser(
    os.environ.get("CMS_PROJECT", "~/Project/20260529_ChemSim/ChemMechSim.jl")
)
# The frozen reference was produced under julia 1.12.7 (ChemMechSim compat is
# "1.12").  A bare `julia` that resolves to another version (e.g. 1.13) can
# differ in the last ulp of the generated rate kernels, which the stiff
# diurnal solve amplifies past the 1e-9 bar — pin via CMS_JULIA="julia +1.12.7".
JULIA_CMD = shlex.split(os.environ.get("CMS_JULIA", "julia"))
HARNESS = os.path.join(REPO, "tests", "julia", "boxcore_fidelity.jl")

# t = 0 .. 43200 s at saveat 600 (0.5 days) = 73 saved rows
N_ROWS = 73
REL_TOL = 1e-9


def _main_checkout_root():
    """Main repo root even when running inside a git worktree."""
    out = subprocess.run(
        ["git", "-C", REPO, "rev-parse", "--git-common-dir"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    # worktree: absolute "<main-root>/.git"; main checkout: relative ".git"
    git_common = os.path.abspath(os.path.join(REPO, out))
    return os.path.dirname(git_common)


def _read_box_csv(path):
    with open(path, encoding="utf-8") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    header = lines[0].split(",")
    rows = np.array([[float(v) for v in ln.split(",")] for ln in lines[1:]])
    return header, rows


@pytest.mark.slow
def test_boxcore_matches_frozen_cbm4_diurnal(tmp_path):
    frozen = os.path.join(
        _main_checkout_root(), "julia_runner", "output", "data", "cbm4", "box_states_diurnal.csv"
    )
    if not os.path.isfile(frozen):
        pytest.skip(f"frozen reference CSV not found (untracked julia_runner/output/data/ box data): {frozen}")

    out_csv = tmp_path / "boxcore_cbm4_diurnal.csv"
    cmd = [
        *JULIA_CMD,
        f"--project={CMS_PROJECT}",
        "--startup-file=no",
        HARNESS,
        "cbm4",
        str(out_csv),
        "0.5",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, (
        f"fidelity harness failed (exit {proc.returncode}):\n"
        f"cmd: {' '.join(cmd)}\n--- stdout ---\n{proc.stdout}\n--- stderr ---\n{proc.stderr}"
    )

    header_new, rows_new = _read_box_csv(out_csv)
    header_ref, rows_ref = _read_box_csv(frozen)

    assert header_new == header_ref, "species header/column order changed vs frozen CSV"
    assert rows_new.shape == (N_ROWS, len(header_new)), rows_new.shape

    # rel_tol 1e-9 model (never == on floats).  The harness feeds the frozen
    # run's exact u0 (the driver's X_INIT literals), so this comparison is
    # expected to be clean — it exists to catch semantic drift in the BoxCore
    # extraction.  (The julia_runner/data/xinit_defaults.json values sit <= 1 ulp off
    # those literals and amplify to ~1e-7..1e-4 through the stiff diurnal
    # solve — far past 1e-9 — which is why the harness does not use them.)
    got = rows_new[:N_ROWS]
    want = rows_ref[:N_ROWS]
    assert np.allclose(got, want, rtol=REL_TOL, atol=0.0)

    # report the achieved tolerance (evidence for the task report)
    denom = np.abs(want)
    rel = np.divide(np.abs(got - want), denom, out=np.zeros_like(denom), where=denom > 0)
    print(f"max relative deviation over first {N_ROWS} rows: {rel.max():.3e}")
