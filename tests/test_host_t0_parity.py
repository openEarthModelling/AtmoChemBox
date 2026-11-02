"""Phase-2 Task 5: t=0 rate-parity gate (real-Fortran het chain vs the
Julia timeline export).

Compiles ``kpp_reference_box/gas_box/t0_rate_check.F90`` inside the
existing ``build_phase1/`` staging site (Task-2/Task-4 assembly: gckpp
objects + the 29-file host closure + the two real het chain files are
already built there) through the Makefile's additive ``t0_rate_check``
target, then runs it DIRECTLY (a pytest-compiled helper, not a box
integration: read-compute-write, NO ODE solve, so no srun per the task
ruling).  The program loads

- ``gen/species_table.csv``            (MW + SR_MW; ConvertAlkToEquiv reads
                                        MW(ind_SALAAL)/MW(ind_SALCAL),
                                        SulfurAqChem's K_MT path reads
                                        SR_MW(ind_SO2/HCl/HNO3)),
- ``gen/scenario/timeline.csv`` first data row (the explicit t=0 row),
- ``gen/ic_het_kpp.csv``               (het-mode IC, molec/cm3),
- ``gen/educt_pin_kpp.csv``            (the 6+3 option-B educt table),

runs the real Fortran het chain ONCE in the driver's exact tick order
(pin-6 BEFORE fill -> host_fill_tick -> fullchem_ConvertAlkToEquiv ->
fullchem_SulfurAqChem -> fullchem_SulfurCldChem -> fupdateHOBr/HOCl=1 ->
fullChem_SetStateHet; no Integrate), and archives one CSV row of the
chain-computed rates to ``kpp_reference_box/output/host_t0_rates.csv``:

    k_mt_1..6, k_cld_1..6, k_mdl, kaqhms, kaqhms2, kheti_sla_1

Gates (controller ruling 2026-11-03 — the plan originally pinned all six
K_CLD rows to rel <= 1e-5, but the timeline ``k_cld_*`` columns are
Julia PRESCRIBED-SCENARIO chain values (LWC=3.0e-7, Hplus=1e-4,
MnII=1e-6, FeIII=5e-6; verified by exact reproduction), while the real
chain derives its cloud inputs from box state (LWC=2.3698e-8 from
aLiq/cldFr, Hplus=1e-3 via GET_HPLUS, metals=0 dust-free).  That plan
defect is fixed in the plan, not the code; rows 1-5 therefore carry NO
threshold and the parity pin moves to the two inputs that are identical
by construction):

- ``test_k_cld_t0_archive_and_decomposition`` — K_CLD(1..5) per-row rel
  errors computed + printed together with the input-gap decomposition
  (H+ 1e-3 vs 1e-4, metals 0 vs 1e-6/5e-6, LWC 2.3698e-8 vs 3.0e-7):
  archive + document, no threshold (finding, not failure).
- ``test_k_cld_6_exact_parity`` — HARD gate: K_CLD(6) rel <= 1e-12 (the
  measured 16-significant-digit match).  Row 6 = SET_SO2's local
  KaqHMS2*FC/[SO2] is H+/LWC/metals-independent — it exercises the whole
  tick order, the molec/cm3 identity, CNVFAC and the SO2 seed, so it is
  the wiring/order/units pin.  A failure here IS a unit/order bug.
- ``test_kheti_sla_1_roundtrip`` — HARD gate: KHETI_SLA_1 rel <= 1e-12
  (timeline column -> glue fill -> State_Chm%KHETI_SLA -> archive round
  trip — pins the T3/T4 glue fill).
- ``test_no_nan`` — every archived value finite.
- ``test_archive_arity`` — the archive CSV carries exactly the 16 pinned
  column names (a dropped column can't pass silently).
- ``test_k_mdl_ratio_reported`` — the program prints the K_MDL
  fortran/julia ratio (archive + print, NO threshold: Julia computes a
  pure closed form vs the Fortran's in-gate coupling, a documented
  deviation — a real difference is a finding, not a failure).

K_MT/KaqHMS are archived with a qualitative note only (the timeline has
no k_mt column; the Julia KaqHMS scenario constants are 0 at t=0).
"""

import csv
import math
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
BOX = REPO / "kpp_reference_box"
BUILD = BOX / "build_phase1"
GAS_BOX = BOX / "gas_box"
TIMELINE = BOX / "gen" / "scenario" / "timeline.csv"
IC = BOX / "gen" / "ic_het_kpp.csv"
EDUCT = BOX / "gen" / "educt_pin_kpp.csv"
SPECIES_TABLE = BOX / "gen" / "species_table.csv"
OUT_CSV = BOX / "output" / "host_t0_rates.csv"

# Hard-gate tolerance (controller ruling 2026-11-03): the two pins are
# measured 16-digit exact matches under the fp8 closure, so 1e-12 is a
# conservative upper bound.  A K_CLD(6)/KHETI_SLA_1 failure here is a
# wiring/order/units bug — never loosen this threshold.
HARD_REL_TOL = 1e-12

# The three scenario-vs-state input gaps behind the K_CLD(1..5)
# disagreement (printed by the archive test for the record; verified in
# the Task-5 NEEDS_CONTEXT investigation, see task-5-report.md).
INPUT_GAPS = (
    "K_CLD(1..5) input gaps (julia prescribed vs fortran state-derived): "
    "H+ 1.0e-4 vs 1.0e-3 mol/L (GET_HPLUS ion balance, pH 3.04); "
    "metals MnII 1.0e-6 FeIII 5.0e-6 vs 0.0 (dust-free box); "
    "LWC 3.0e-7 vs 2.3698e-8 m3/m3 (aLiq*AIRDEN*1e-3/cldFr)"
)

# Assembled from the staged sources (gitignored build tree) when the
# Task-2/Task-4 assembly is absent on a fresh clone.
pytestmark = pytest.mark.skipif(
    not (BUILD / "host" / "Headers").is_dir(),
    reason="build_phase1/ assembly missing — run: bash kpp_reference_box/build_phase1.sh gas",
)


def _timeline_t0():
    """First data row of the scenario timeline (the explicit t=0 row)."""
    with open(TIMELINE) as fh:
        reader = csv.reader(fh)
        header = next(reader)
        row = next(reader)
    data = dict(zip(header, row))
    assert float(data["t_s"]) == 0.0, "first data row is not the t=0 row"
    return {k: float(v) for k, v in data.items()}


@pytest.fixture(scope="module")
def t0_run():
    """Stage + compile + run t0_rate_check once for the module.

    Returns (archived dict, stdout).
    """
    for path in (TIMELINE, IC, EDUCT, SPECIES_TABLE):
        if not path.is_file():
            pytest.skip(
                f"{path.name} missing — run: bash kpp_reference_box/build_phase1.sh export"
            )
    for name in (
        "kpp_box_host_glue.F90",
        "t0_rate_check.F90",
        "Makefile",
    ):
        src = GAS_BOX / name
        if not src.is_file():
            pytest.fail(f"missing source: {src}", pytrace=False)
        shutil.copy2(src, BUILD / name)
    make = subprocess.run(
        ["make", "t0_rate_check"], cwd=BUILD, capture_output=True, text=True
    )
    if make.returncode != 0:
        pytest.fail(
            "make t0_rate_check failed:\n"
            f"{make.stdout[-1500:]}\n{make.stderr[-4000:]}",
            pytrace=False,
        )
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    run = subprocess.run(
        [
            "./t0_rate_check.exe",
            "species_database.yml",
            str(TIMELINE),
            str(IC),
            str(EDUCT),
            str(SPECIES_TABLE),
            str(OUT_CSV),
        ],
        cwd=BUILD,
        capture_output=True,
        text=True,
    )
    if run.returncode != 0:
        pytest.fail(
            f"t0_rate_check exited {run.returncode}:\n"
            f"{run.stdout[-3000:]}\n{run.stderr[-3000:]}",
            pytrace=False,
        )
    with open(OUT_CSV) as fh:
        reader = csv.reader(fh)
        header = next(reader)
        row = next(reader)
    archived = dict(zip(header, row))
    archived = {k: float(v) for k, v in archived.items()}
    return archived, run.stdout


def test_k_cld_t0_archive_and_decomposition(t0_run):
    # K_CLD(1..5): archive + decomposition, NO threshold (controller
    # ruling 2026-11-03): the timeline k_cld_* columns are prescribed-
    # scenario values whose inputs (H+/metals/LWC) the Fortran chain
    # derives from box state — the disagreement is the finding, not a
    # failure.  The rel errors and the input gaps land in the pytest
    # output for the record.
    archived = t0_run[0]
    want = _timeline_t0()
    for i in range(1, 6):
        got = archived[f"k_cld_{i}"]
        ref = want[f"k_cld_{i}"]
        rel = math.inf if ref == 0.0 else abs(got - ref) / abs(ref)
        assert math.isfinite(rel), (
            f"K_CLD({i}) rel error not finite: fortran={got!r} julia={ref!r}"
        )
        print(f"K_CLD({i}) t=0 rel = {rel:.4e} (fortran={got:.6e} julia={ref:.6e})")
    print(INPUT_GAPS)


def test_archive_arity(t0_run):
    # The archive CSV must carry EXACTLY the 16 pinned columns — a
    # dropped (or renamed) column would otherwise pass silently through
    # the KeyError-free paths (test_no_nan iterates what IS there).
    archived = t0_run[0]
    expected = (
        [f"k_mt_{i}" for i in range(1, 7)]
        + [f"k_cld_{i}" for i in range(1, 7)]
        + ["k_mdl", "kaqhms", "kaqhms2", "kheti_sla_1"]
    )
    assert sorted(archived) == sorted(expected), (
        f"archive column drift: got {sorted(archived)} want {sorted(expected)}"
    )


def test_k_cld_6_exact_parity(t0_run):
    # HARD gate: K_CLD(6) is the wiring/order/units pin.  Row 6 =
    # SET_SO2's local KaqHMS2*FC/[SO2] is H+/LWC/metals-independent, so
    # it must reproduce the Julia column exactly (measured: all 16
    # significant digits under the fp8 closure).
    archived = t0_run[0]
    want = _timeline_t0()
    got = archived["k_cld_6"]
    ref = want["k_cld_6"]
    rel = abs(got - ref) / abs(ref)
    assert rel <= HARD_REL_TOL, (
        f"K_CLD(6) t=0 parity broken: fortran={got!r} "
        f"julia={ref!r} rel={rel:.3e} (> {HARD_REL_TOL}) — "
        "unit/order/tick bug in the T3/T4/T5 wiring"
    )
    print(f"K_CLD(6) t=0 rel = {rel:.3e}")


def test_kheti_sla_1_roundtrip(t0_run):
    # HARD gate: the KHETI_SLA(1,1,1,1) round trip — timeline column ->
    # host_fill_tick glue fill -> State_Chm%KHETI_SLA -> archive — pins
    # the T3/T4 glue fill (measured: exact identity).
    archived = t0_run[0]
    want = _timeline_t0()
    got = archived["kheti_sla_1"]
    ref = want["KHETI_SLA_1"]
    rel = abs(got - ref) / abs(ref)
    assert rel <= HARD_REL_TOL, (
        f"KHETI_SLA_1 round-trip broken: fortran={got!r} "
        f"timeline={ref!r} rel={rel:.3e} (> {HARD_REL_TOL}) — "
        "glue fill drift in the T3/T4 wiring"
    )
    print(f"KHETI_SLA_1 round-trip rel = {rel:.3e}")


def test_no_nan(t0_run):
    # Every archived rate must be finite (K_MT/K_CLD/K_MDL/KaqHMS/
    # KaqHMS2/KHETI_SLA_1 — the chain's degenerate-input paths included).
    archived = t0_run[0]
    for name, value in archived.items():
        assert math.isfinite(value), f"archived {name} is not finite: {value!r}"


def test_k_mdl_ratio_reported(t0_run):
    # K_MDL: archive + printed fortran/julia ratio, NO threshold (Julia's
    # documented deviation: pure closed form vs the Fortran's in-gate
    # coupling — a real difference is a finding, not a failure).
    stdout = t0_run[1]
    hits = [ln for ln in stdout.splitlines() if ln.strip().startswith("T0 K_MDL ratio")]
    assert len(hits) == 1, f"expected exactly one 'T0 K_MDL ratio' line, got {hits!r}"
    ratio = float(hits[0].split("=", 1)[1])
    assert math.isfinite(ratio)
    print(f"K_MDL t=0 fortran/julia ratio = {ratio:.4e}")
