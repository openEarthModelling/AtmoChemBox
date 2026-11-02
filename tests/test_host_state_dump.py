"""Phase-2 Task 3: host-state glue + host_state_dump helper program.

Compiles ``kpp_reference_box/gas_box/kpp_box_host_glue.F90`` and
``host_state_dump.F90`` inside the existing ``build_phase1/`` staging site
(Task-2 assembly: gckpp objects + the 29-file host closure are already
built there) through the Makefile's additive ``host_state_dump`` target,
then runs the dump DIRECTLY (a pytest-compiled helper, not a box
integration: it fills one host state at t=0 and prints — no ODE solve, so
no srun per the task ruling), feeding

- ``gen/scenario/timeline.csv`` first data row (the explicit t=0 row), and
- ``gen/ic_het_kpp.csv`` (het-mode IC, molec/cm3)

and asserts the stdout contract from the task brief:

- ``SO2_v/v == C_SO2/numden`` recomputed here from the two CSVs
  (rel <= 1e-6; the closure compiles classic fp=4, so Species%Conc /
  AIRNUMDEN storage sets a ~1.2e-7 rounding floor the tolerance must cover)
- ``FRLAND == 0`` (constructed marine sea-salt scenario value)
- the 6 logical Input_Opt switches + 2 Do_SulfateMod flags printed with
  verbatim-matched values; GAMMA_HO2 (the 7th switch) is per-tick from the
  timeline and is compared numerically against the CSV column
- the NaN scan over every filled State_Met/State_Chm/Species value passes
"""

import csv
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

# The 6 logical switches + 2 Do_SulfateMod flags, printed verbatim-stable
# (GAMMA_HO2, the 7th Input_Opt switch, is timeline-driven -> numeric test).
EXPECTED_SWITCH_LINES = [
    "SWITCH ITS_A_FULLCHEM_SIM=T",
    "SWITCH LCONV=F",
    "SWITCH LMETALCATSO2=T",
    "SWITCH LPSCCHEM=F",
    "SWITCH LWETD=F",
    "SWITCH TurnOffHetRates=F",
    "SWITCH Do_SulfateMod_SeaSalt=F",
    "SWITCH Do_SulfateMod_Cld=F",
]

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


def _ic():
    """gen/ic_het_kpp.csv as {species name: molec/cm3}."""
    with open(IC) as fh:
        reader = csv.reader(fh)
        next(reader)  # kpp_index,kpp_name,value
        return {name: float(val) for _idx, name, val in reader}


def _num_after(stdout, prefix):
    """Parse the float after '=' on the unique line starting with prefix."""
    hits = [ln for ln in stdout.splitlines() if ln.strip().startswith(prefix)]
    assert len(hits) == 1, f"expected exactly one {prefix!r} line, got {hits!r}"
    return float(hits[0].split("=", 1)[1])


@pytest.fixture(scope="module")
def dump_stdout():
    """Stage + compile + run host_state_dump once for the module."""
    for path in (TIMELINE, IC):
        if not path.is_file():
            pytest.skip(f"{path.name} missing — run: bash kpp_reference_box/build_phase1.sh export")
    for name in ("kpp_box_host_glue.F90", "host_state_dump.F90", "Makefile"):
        src = GAS_BOX / name
        if not src.is_file():
            pytest.fail(f"missing glue source: {src}", pytrace=False)
        shutil.copy2(src, BUILD / name)
    make = subprocess.run(
        ["make", "host_state_dump"], cwd=BUILD, capture_output=True, text=True
    )
    if make.returncode != 0:
        pytest.fail(
            "make host_state_dump failed:\n"
            f"{make.stdout[-1500:]}\n{make.stderr[-4000:]}",
            pytrace=False,
        )
    run = subprocess.run(
        ["./host_state_dump.exe", "species_database.yml", str(TIMELINE), str(IC)],
        cwd=BUILD,
        capture_output=True,
        text=True,
    )
    if run.returncode != 0:
        pytest.fail(
            f"host_state_dump exited {run.returncode}:\n"
            f"{run.stdout[-2000:]}\n{run.stderr[-2000:]}",
            pytrace=False,
        )
    return run.stdout


def test_so2_vv_matches_ic_over_numden(dump_stdout):
    # Review-focus 1: the v/v mapping pinned by CSV arithmetic.  State_Chm
    # species carry v/v = C/AIRNUMDEN (SET_SO2's CNVFAC inverts exactly the
    # constructed AIRDEN), so the printed SO2 v/v must equal the IC SO2
    # number density divided by the timeline numden column.
    got = _num_after(dump_stdout, "SO2_v/v=")
    want = _ic()["SO2"] / _timeline_t0()["numden"]
    assert abs(got - want) / want <= 1e-6


def test_frland_zero(dump_stdout):
    # Review-focus 3: constructed-constant sanity — marine sea-salt box.
    assert _num_after(dump_stdout, "FRLAND=") == 0.0


def test_switches_verbatim(dump_stdout):
    # Review-focus 4: the 6 logical switches + 2 Do_SulfateMod flags,
    # printed and matched verbatim (value table from the plan's fact table).
    lines = {ln.strip() for ln in dump_stdout.splitlines()}
    for want in EXPECTED_SWITCH_LINES:
        assert want in lines, f"missing verbatim switch line: {want!r}"


def test_gamma_ho2_from_timeline(dump_stdout):
    # 7th Input_Opt switch: per-tick from the timeline gamma_HO2 column
    # (fp=4 storage -> rel tolerance, same floor as the SO2 check).
    got = _num_after(dump_stdout, "SWITCH GAMMA_HO2=")
    want = _timeline_t0()["gamma_HO2"]
    assert abs(got - want) / want <= 1e-6


def test_nan_scan_pass(dump_stdout):
    assert "NAN_SCAN=PASS" in dump_stdout
