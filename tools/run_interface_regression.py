"""Run the M1 to M4 acceptance checks in a fresh directory and replay their report."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

HOST = Path(__file__).resolve().parents[1]
THREADS = dict.fromkeys(("JULIA_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                         "MKL_NUM_THREADS", "OMP_NUM_THREADS"), "1")
TESTS = Path("julia_runner/test")
REFERENCE_FILES = {"radau": "soot_ozone_ref.csv", "plog-reference": "plog_ref_rates.csv"}
PYTEST_FILES = ("fullchem_freeze_unstripped", "het_aqueous_params", "het_halide_params",
                "het_hg_params", "het_k_mt_params", "het_reaction_classifier", "het_so2_mp_params",
                "het_uptake_params", "kpp_phase1_export", "runner_structure")
PROBE = """using ChemMechSim
@assert realpath(pathof(ChemMechSim)) == realpath(joinpath(ARGS[1], "src", "ChemMechSim.jl"))
@assert realpath(Base.active_project()) == realpath(joinpath(ARGS[1], "Project.toml"))
println("Julia ", VERSION, ", ChemMechSim ", pkgversion(ChemMechSim))
println(pathof(ChemMechSim))
println(Base.active_project())"""


@dataclass(frozen=True)
class Check:
    name: str
    milestone: str
    command: list[str]
    requires: tuple[str, ...] = ()


def checks(cms, output, full, *, schema=2):
    julia = ["julia", "--startup-file=no", "--color=no", f"--project={cms}"]
    py = ["uv", "run", "--no-project", "--python", "3.12", "--with-requirements",
          "tools/interface-regression-requirements.txt", "python"]
    yield Check("environment", "M1", [*julia, "-e", PROBE, str(cms)])
    generated = schema == 2
    soot_ref = cms / "examples/validation/soot_ozone_ref.csv"
    if generated:
        soot_ref = output / REFERENCE_FILES["radau"]
        interpreter = py if full else [sys.executable]
        yield Check("radau", "M4", [*interpreter, str(cms / "examples/validation/soot_ozone_ref.py"),
                                    "--output", str(soot_ref)])
    if full:
        if generated:
            yield Check("plog-reference", "M1", [*py, str(cms / "test/tools/plog_ref.py"),
                                                 "--output", str(output / REFERENCE_FILES["plog-reference"])])
        yield Check("package", "M1", [*julia, "-e", "using Pkg; Pkg.test()"],
                    ("radau", "plog-reference") if generated else ())
        runs = []
        for variant, suffix in (("bath", ""), ("native", "_unstripped")):
            for case in ("noise", "legacy", "interfaces"):
                name = f"{variant}-{case}"
                runs.append(name)
                backend = "legacy" if case == "noise" else case
                argv = [*julia, str(TESTS / "run_interface_trajectory.jl"),
                        "geoschem_fullchem_het_1480" + suffix, str(output / variant / case),
                        "--backend", backend]
                if case == "noise":
                    argv.append("--tight")
                yield Check(name, "M3", argv)
        yield Check("trajectories", "M3", [*py, str(TESTS / "compare_interface_trajectories.py"),
                                           str(output)], tuple(runs))
    yield Check("interfaces", "M1 M2 M4", [*julia, str(cms / "test/interfaces/runtests.jl")],
                ("radau",) if generated else ())
    yield Check("r784", "M2", [*julia, str(TESTS / "test_geos_interfaces.jl"),
                                *(["--fortran"] if full else [])])
    yield Check("sources", "M3", [*julia, str(TESTS / "test_interface_sources.jl")])
    yield Check("soot", "M4", [*julia, str(cms / "examples/interfaces/soot_ozone.jl")])
    validator = [sys.executable, str(TESTS / "check_soot_regression.py"), str(output / "soot.log")]
    yield Check("soot-accuracy", "M4", [*validator, str(soot_ref)],
                ("soot", "radau") if generated else ("soot",))
    if not full:
        return
    for name, script in (("box", "test_geos_interface_box"), ("kpp", "interface_kpp"),
                         ("uptake", "test_interface_uptake"), ("volume", "test_interface_volume"),
                         ("gas", "test_geos_rates"), ("heterogeneous", "test_geos_het_rates"),
                         ("state", "test_statechain")):
        yield Check(name, "M3", [*julia, str(TESTS / f"{script}.jl")])
    yield Check("hg", "M3", [*julia, str(TESTS / "test_interface_hg.jl"), "--fortran", "--box"])
    yield Check("python", "M3", [*py, "-m", "pytest", "-q", "--junitxml", str(output / "pytest.xml"),
                                 *(f"tests/test_{name}.py" for name in PYTEST_FILES)])
    if not generated:
        yield Check("radau", "M4", [*py, str(output / "soot_ozone_ref.py")])
        yield Check("soot-independent", "M4", [*validator, str(output / "soot_ozone_ref.csv")],
                    ("soot", "radau"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def repository(directory, patterns):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=directory)

    files = sorted({p for pat in patterns for p in directory.glob(pat) if p.is_file()})
    return dict(path=str(directory), head=git("rev-parse", "HEAD").decode().strip(),
                status=git("status", "--porcelain").decode().splitlines(),
                diff_sha256=hashlib.sha256(git("diff", "HEAD", "--binary")).hexdigest(),
                inputs={str(p.relative_to(directory)): digest(p) for p in files})


def version(tool):
    try:
        output = subprocess.check_output([tool, "--version"], text=True, stderr=subprocess.STDOUT)
        return output.partition("\n")[0].strip() or None
    except (OSError, subprocess.CalledProcessError):
        return None


def publish(path, contents):
    with tempfile.NamedTemporaryFile(dir=path.parent, mode="w", encoding="utf-8", delete=False) as temp:
        temp.write(contents)
    Path(temp.name).replace(path)


def write_json(path, data):
    publish(path, json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def require_reference(output, name):
    path = output / REFERENCE_FILES[name]
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"missing or empty reference table {path.name}")


def execute(check, output):
    print(f"Running {check.name}", flush=True)
    log = output / f"{check.name}.log"
    env = {**os.environ, **THREADS, "PYTEST_ADDOPTS": "", "CHEMMECHSIM_REFERENCE_DIR": str(output)}
    with log.open("wb") as stream:
        try:
            status = subprocess.run(check.command, cwd=HOST, env=env, stdout=stream,
                                    stderr=subprocess.STDOUT).returncode
            if status == 0 and check.name in REFERENCE_FILES:
                require_reference(output, check.name)
        except ValueError as exc:
            stream.write(str(exc).encode())
            status = 1
        except OSError as exc:
            stream.write(str(exc).encode())
            status = 127
    write_json(output / f"{check.name}.json", dict(exit=status, sha256=digest(log)))
    print(f"{check.name} exited {status}", flush=True)
    return status


def run(cms, output, full, jobs):
    if not (cms / "src/ChemMechSim.jl").is_file():
        raise ValueError("--cms must point to a ChemMechSim.jl checkout")
    output.mkdir(parents=True, exist_ok=False)
    # Before runtime references, the generators wrote into the checkout. Keep the
    # old plan for those revisions and ignore stray untracked CSVs on new ones.
    tracked = subprocess.check_output(["git", "ls-files", "--", "examples/validation/soot_ozone_ref.csv"],
                                      cwd=cms)
    schema = 1 if tracked else 2
    plan = list(checks(cms, output, full, schema=schema))
    meta = dict(schema=schema, started=datetime.now(timezone.utc).isoformat(), full=full,
                threads=THREADS, jobs=jobs, output=str(output), python=sys.version,
                tools={t: version(t) for t in ("julia", "uv", "gfortran")},
                checks=[asdict(c) for c in plan],
                cms=repository(cms, ["Project.toml", "Manifest.toml", "src/**/*.jl", "test/**/*.jl",
                                     "examples/interfaces/*.jl", "examples/validation/soot_ozone_ref.py",
                                     "test/tools/plog_ref.py", "test/tools/plog_mech.yaml",
                                     *(["examples/validation/soot_ozone_ref.csv",
                                        "test/data/plog_ref_rates.csv"] if schema == 1 else [])]),
                host=repository(HOST, ["mechanisms/geoschem_*/*het*.yaml", "mechanisms/*/*hg.yaml",
                                       "julia_runner/src/**/*.jl", "julia_runner/drivers/het_box.jl",
                                       "julia_runner/src/GEOS_Chem/interfaces/sources.tsv", "julia_runner/data/*",
                                       "julia_runner/test/*.jl", "julia_runner/test/*.F90", "julia_runner/test/*.py",
                                       "tests/test_het_*.py", "tests/test_kpp_phase1_export.py",
                                       "tests/test_fullchem_freeze_unstripped.py", "tests/test_runner_structure.py",
                                       "tools/*interface*", "kpp_reference_box/gen/gckpp_*.F90",
                                       "kpp_reference_box/gen/census.json", "kpp_reference_box/gen/species_table.csv",
                                       "kpp_reference_box/gen/scenario/*.csv", "kpp_reference_box/mech/*.F90",
                                       "kpp_reference_box/precompute/parse_gckpp.py",
                                       "origin_mechanisms/geoschem_14.8.0/species_database.yml"]))
    write_json(output / "run.json", meta)
    generator = cms / "examples/validation/soot_ozone_ref.py"
    if schema == 1 and full and generator.is_file():
        shutil.copyfile(generator, output / generator.name)
    if execute(plan[0], output) == 0:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = {c.name: pool.submit(execute, c, output) for c in plan[1:] if not c.requires}
            for check in sorted((c for c in plan if c.requires), key=lambda c: len(c.requires)):
                if all(futures[name].result() == 0 for name in check.requires):
                    futures[check.name] = pool.submit(execute, check, output)
    artifacts = {str(p.relative_to(output)): digest(p) for p in sorted(output.rglob("*"))
                 if p.is_file() and p.name not in ("report.md", "report.json")}
    write_json(output / "checksums.json", artifacts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True, dest="action")
    start = sub.add_parser("run", help="start a fresh regression")
    start.add_argument("--cms", required=True, type=Path)
    start.add_argument("--output", required=True, type=Path)
    start.add_argument("--jobs", type=int, default=1)
    start.add_argument("--quick", action="store_true", help="run a partial check only")
    sub.add_parser("report", help="verify and rebuild offline").add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.action == "run":
        if args.jobs < 1:
            parser.error("--jobs must be positive")
        try:
            run(args.cms.resolve(), output, not args.quick, args.jobs)
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            parser.error(str(exc))
    from interface_report import report
    return report(output)


if __name__ == "__main__":
    sys.exit(main())
