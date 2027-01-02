import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from test_soot_regression import EQUILIBRIUM, HEADER, REFERENCE

RUNNER = Path(__file__).resolve().parents[1] / "tools/run_interface_regression.py"
JULIA = """#!/usr/bin/env python3
import os, sys
from pathlib import Path
mode = os.getenv("TEST_JULIA")
name = Path(sys.argv[-1]).name
if name == "--version":
    sys.exit(0)
elif "-e" in sys.argv:
    if mode == "wrong-project":
        sys.exit(1)
    print("Julia 1.12.7, ChemMechSim 1.5.0")
    print(Path(sys.argv[-1]) / "src/ChemMechSim.jl")
    print(Path(sys.argv[-1]) / "Project.toml")
elif name == "soot_ozone.jl":
    if mode == "solver-error":
        sys.exit(7)
    print(Path(__file__).with_suffix(".csv").read_text(), end="")
else:
    if name == "runtests.jl" and mode != "legacy":
        refs = Path(os.environ["CHEMMECHSIM_REFERENCE_DIR"])
        assert (refs / "soot_ozone_ref.csv").is_file()
    labels = {
        "runtests.jl": ["C0 C1 C2 C3 C4 C5 C6 C7 C7b C8 C9 C10 CT1", "Closed hydrogen",
                       "Two aerosol sizes", "Soot oxidation", "CT2"],
        "test_geos_interfaces.jl": ["fullchem 14.8.0 R784.c1"],
        "test_interface_sources.jl": ["Assembled channel RHS, geoschem_fullchem_het" + suffix
                                      for suffix in ("_1480", "_1480_unstripped", "")],
    }
    if mode == "silent":
        labels["runtests.jl"].clear()
    if mode == "missing-case":
        labels["runtests.jl"].remove("CT2")
    if mode == "one-variant":
        labels["test_interface_sources.jl"] = labels["test_interface_sources.jl"][:1]
    for label in labels[name]:
        print("Test Summary: | Pass  Total  Time")
        if mode in ("interleaved", "missing-row", "unknown-message"):
            print("┌ Info: const-V ignition")
            print("│   T_max = 2884.259")
            print("└   T_end = 2884.259")
            print("Elapsed test/interfaces/wall.jl 3.51 s")
            print("Running test/interfaces/surface.jl")
        if mode == "unknown-message" and label == "CT2":
            print("Running test without a filename")
        if mode == "missing-row" and label == "CT2":
            continue
        total = 2 if mode == "bad-count" and label == "CT2" else 1
        print(label, "| 1", total, "0.1s")
"""


def cli(*args):
    return subprocess.run([sys.executable, RUNNER, *args], text=True, capture_output=True)


@pytest.fixture
def quick(tmp_path, monkeypatch):
    cms = tmp_path / "CMS checkout"
    (cms / "src").mkdir(parents=True)
    (cms / "src/ChemMechSim.jl").touch()
    (cms / "Project.toml").write_text('name = "ChemMechSim"\nversion = "1.5.0"\n')
    ref = cms / "examples/validation/soot_ozone_ref.py"
    ref.parent.mkdir(parents=True)
    table = "\n".join([HEADER, *REFERENCE]) + "\n"
    ref.write_text("import sys\nassert sys.argv[1] == '--output'\n"
                   "with open(sys.argv[2], 'x') as stream:\n"
                   f"    stream.write({table!r})\n")
    subprocess.run(["git", "init", "-q"], cwd=cms, check=True)
    subprocess.run(["git", "add", "."], cwd=cms, check=True)
    subprocess.run(["git", "-c", "user.name=test", "-c", "user.email=test@example.org",
                    "-c", "core.hooksPath=/dev/null", "commit", "--no-gpg-sign", "-qm", "fixture"],
                   cwd=cms, check=True)
    julia = tmp_path / "julia"
    julia.write_text(JULIA)
    julia.chmod(0o755)
    rows = [f"kinetics,{HEADER},gamma_net_60,gamma_net_600", EQUILIBRIUM,
            *(f"explicit,{line},1.6e-5,1.5e-6" for line in REFERENCE)]
    julia.with_suffix(".csv").write_text("\n".join(rows) + "\n")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    out = tmp_path / "new evidence"
    return cms, out, ("run", "--cms", cms, "--output", out, "--quick", "--jobs", "2")


def test_quick_replays_offline_and_refuses_overwrite(quick, monkeypatch):
    cms, root, args = quick
    monkeypatch.setenv("CHEMMECHSIM_REFERENCE_DIR", str(root / "stale"))
    result = cli(*args)
    assert result.returncode == 0, result.stderr + result.stdout
    reports = {p.name: p.read_bytes() for p in (root / "report.json", root / "report.md")}
    data = json.loads(reports["report.json"])
    assert data["profile"] == "quick" and data["status"] == "PASS"
    assert "ChemMechSim 1.5.0" in data["checks"]["environment"]["version"]
    assert data["checks"]["soot-accuracy"]["soot"]["cases"] == 8
    assert data["checks"]["radau"]["status"] == "PASS"
    assert "plog-reference" not in data["checks"]
    assert (root / "soot_ozone_ref.csv").read_text().splitlines() == [HEADER, *REFERENCE]
    assert not list(cms.rglob("*.csv"))
    assert b"partial" in reports["report.md"].lower()
    assert cli(*args).returncode != 0
    assert reports == {name: (root / name).read_bytes() for name in reports}
    cms.rename(cms.with_name("unavailable"))
    monkeypatch.setenv("PATH", "")
    moved = root.rename(root.with_name("copied evidence"))
    for name in reports:
        (moved / name).unlink()
    assert cli("report", moved).returncode == 0
    assert reports == {name: (moved / name).read_bytes() for name in reports}


def test_full_plan_generates_each_table_once(quick, monkeypatch):
    cms, output, _ = quick
    monkeypatch.syspath_prepend(str(RUNNER.parent))
    from run_interface_regression import checks

    plan = list(checks(cms, output, True))
    tasks = {check.name: check for check in plan}
    assert len(tasks) == len(plan) == 25
    assert "soot-independent" not in tasks
    assert tasks["package"].requires == ("radau", "plog-reference")
    assert tasks["interfaces"].requires == ("radau",)
    assert tasks["soot-accuracy"].requires == ("soot", "radau")
    assert tasks["radau"].command[-2:] == ["--output", str(output / "soot_ozone_ref.csv")]
    assert tasks["soot-accuracy"].command[-1] == tasks["radau"].command[-1]
    assert tasks["plog-reference"].command[-2:] == ["--output", str(output / "plog_ref_rates.csv")]


def test_legacy_checkout_replays_without_its_source(quick, monkeypatch):
    cms, root, args = quick
    monkeypatch.setenv("TEST_JULIA", "legacy")
    fixture = cms / "examples/validation/soot_ozone_ref.csv"
    fixture.write_text("\n".join([HEADER, *REFERENCE]) + "\n")
    subprocess.run(["git", "add", str(fixture)], cwd=cms, check=True)
    assert cli(*args).returncode == 0
    assert json.loads((root / "run.json").read_text())["schema"] == 1
    cms.rename(cms.with_name("gone"))
    monkeypatch.setenv("PATH", "")
    assert cli("report", root).returncode == 0
    assert "radau" not in json.loads((root / "report.json").read_text())["checks"]


@pytest.mark.parametrize("generator", ["raise SystemExit(5)", "pass", "import sys; open(sys.argv[-1], 'w').close()",
                                       "import os, sys; os.mkdir(sys.argv[-1])"])
def test_missing_soot_reference_blocks_consumers(quick, generator):
    cms, root, args = quick
    (cms / "examples/validation/soot_ozone_ref.py").write_text(generator)
    assert cli(*args).returncode == 1
    checks = json.loads((root / "report.json").read_text())["checks"]
    assert checks["radau"]["status"] == "FAIL"
    for name in ("soot-accuracy", "interfaces"):
        assert checks[name]["status"] == "NOT RUN"
        assert "radau" in checks[name]["reason"]
    assert checks["r784"]["status"] == "PASS"


def test_wrong_project_leaves_other_stages_unrun(quick, monkeypatch):
    _, root, args = quick
    monkeypatch.setenv("TEST_JULIA", "wrong-project")
    assert cli(*args).returncode == 1
    data = json.loads((root / "report.json").read_text())
    assert data["status"] == "FAIL"
    assert data["stages"] == {"M1": "FAIL", "M2": "NOT RUN", "M3": "NOT RUN", "M4": "NOT RUN"}
    assert data["checks"]["r784"]["reason"] == "blocked by environment"
    assert not (root / "r784.log").exists()


def test_interleaved_julia_diagnostics_preserve_counts(quick, monkeypatch):
    _, root, args = quick
    monkeypatch.setenv("TEST_JULIA", "interleaved")
    assert cli(*args).returncode == 0
    data = json.loads((root / "report.json").read_text())
    assert data["checks"]["interfaces"]["passed"] == 5


@pytest.mark.parametrize("mode", [
    "silent", "missing-case", "solver-error", "one-variant", "missing-row", "bad-count", "unknown-message",
])
def test_check_failure(quick, monkeypatch, mode):
    _, root, args = quick
    monkeypatch.setenv("TEST_JULIA", mode)
    assert cli(*args).returncode != 0
    data = json.loads((root / "report.json").read_text())
    assert data["status"] == "FAIL"
    checks = data["checks"]
    if mode == "solver-error":
        assert checks["soot"]["exit"] == 7 and checks["soot"]["status"] == "FAIL"
        assert checks["soot-accuracy"]["status"] == "NOT RUN"
    elif mode == "one-variant":
        assert checks["sources"]["status"] == "FAIL"
    else:
        assert checks["interfaces"]["status"] == "FAIL"
    assert checks["r784"]["status"] == "PASS"


@pytest.mark.parametrize("damage", ["modified", "reference", "missing", "incomplete", "malformed", "missing-run"])
def test_replay_replaces_stale_pass(quick, damage):
    _, root, args = quick
    assert cli(*args).returncode == 0
    manifest = root / "checksums.json"
    if damage == "modified":
        (root / "r784.log").write_text("changed\n")
    elif damage == "reference":
        (root / "soot_ozone_ref.csv").write_text("changed\n")
    elif damage == "missing":
        (root / "sources.json").unlink()
    elif damage == "missing-run":
        (root / "run.json").unlink()
    elif damage == "incomplete":
        run = root / "run.json"
        plan = json.loads(run.read_text())
        plan["checks"].pop()
        run.write_text(json.dumps(plan))
        hashes = json.loads(manifest.read_text())
        hashes["run.json"] = hashlib.sha256(run.read_bytes()).hexdigest()
        manifest.write_text(json.dumps(hashes))
    else:
        manifest.write_text("[]")
    result = cli("report", root)
    assert result.returncode != 0 and "Traceback" not in result.stderr
    assert json.loads((root / "report.json").read_text())["status"] == "FAIL"
    assert "FAIL" in (root / "report.md").read_text()


def test_bad_report_path(tmp_path):
    result = cli("report", tmp_path / "absent")
    assert result.returncode != 0 and "Traceback" not in result.stderr


def test_foreign_run_is_untouched(tmp_path):
    (tmp_path / "run.json").write_text('{"model":"other"}')
    for name in ("report.md", "report.json", "report.tmp"):
        (tmp_path / name).write_text("prior result")
    assert cli("report", tmp_path).returncode != 0
    assert all(p.read_text() == "prior result" for p in tmp_path.glob("report.*"))
    assert len(list(tmp_path.iterdir())) == 4
