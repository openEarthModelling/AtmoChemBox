"""Run the M1 to M4 acceptance checks in a fresh directory and replay their report."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from contextlib import ExitStack
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

from interface_scheduler import (GB, activity_lock, cancel_on_signal, child_process,
                                 default_lock, job_slot, memory_status)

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


def memory_estimate(check):
    if check.name == "package":
        return 24 * GB
    if check.name.startswith(("bath-", "native-")):
        return 6 * GB
    return (4 if check.command[0] == "julia" else 1) * GB


def launch(check, output, host, env, resources):
    print(f"Running {check.name}", flush=True)
    with (output / f"{check.name}.log").open("wb") as stream:
        try:
            return resources.enter_context(child_process(
                check.command, cwd=host, env=env, stdout=stream, stderr=subprocess.STDOUT))
        except OSError as exc:
            stream.write(str(exc).encode())
            return None


def complete(name, output, status, started):
    started_epoch, started_clock = started
    elapsed = time.monotonic() - started_clock
    log = output / f"{name}.log"
    if status == 0 and name in REFERENCE_FILES:
        try:
            require_reference(output, name)
        except ValueError as exc:
            with log.open("a") as stream:
                print(exc, file=stream)
            status = 1
    write_json(output / f"{name}.json", dict(exit=status, sha256=digest(log),
                                             start_time_s=started_epoch, elapsed_s=elapsed))
    print(f"{name} exited {status}", flush=True)
    return status


def run_checks(plan, output, host, jobs, lock, timeout):
    env = {**os.environ, **THREADS, "PYTEST_ADDOPTS": "-p no:cacheprovider",
           "CHEMMECHSIM_REFERENCE_DIR": str(output)}
    pending, active, results = list(plan), {}, {}
    idle_since = time.monotonic()
    with cancel_on_signal() as stop, ExitStack() as cleanup:
        while pending or active:
            if stop():
                raise SystemExit(128 + stop())
            if active:
                idle_since = time.monotonic()
                limit, used = memory_status()
                if limit is not None and used >= limit - min(3 * GB, limit // 16):
                    raise ValueError(f"memory reserve reached ({used}/{limit} bytes), stopping owned checks")
            for name, (proc, resources, started) in list(active.items()):
                if proc.poll() is not None:
                    resources.close()
                    del active[name]
                    results[name] = complete(name, output, proc.returncode, started)

            blocked = "unresolved test dependencies"
            for check in pending.copy():
                if len(active) >= jobs or stop():
                    break
                requires = () if check.name == "environment" else ("environment", *check.requires)
                if any(results.get(dep) for dep in requires):
                    results[check.name] = 1
                    pending.remove(check)
                    continue
                if any(dep not in results for dep in requires):
                    continue
                with ExitStack() as resources:
                    try:
                        register = resources.enter_context(job_slot(
                            lock, memory_estimate(check), timeout=0, stop=stop, allow_solo=True))
                    except TimeoutError as exc:
                        blocked = str(exc)
                        continue
                    pending.remove(check)
                    started = time.time(), time.monotonic()
                    proc = launch(check, output, host, env, resources)
                    if proc is None:
                        results[check.name] = complete(check.name, output, 127, started)
                    else:
                        register(proc.pid)
                        active[check.name] = (proc, cleanup.enter_context(resources.pop_all()), started)
            if not active and pending and time.monotonic() - idle_since >= timeout:
                raise TimeoutError(f"no check could start within {timeout}s ({blocked})")
            if active or pending:
                time.sleep(0.1)
    return results


def run(cms, output, full, jobs, *, host=HOST, lock=None, timeout=900):
    lock = default_lock() if lock is None else lock
    if not (cms / "src/ChemMechSim.jl").is_file():
        raise ValueError("--cms must point to a ChemMechSim.jl checkout")
    output.mkdir(parents=True, exist_ok=False)
    # Before runtime references, the generators wrote into the checkout. Keep the
    # old plan for those revisions and ignore stray untracked CSVs on new ones.
    tracked = subprocess.check_output(["git", "ls-files", "--", "examples/validation/soot_ozone_ref.csv"],
                                      cwd=cms)
    schema = 1 if tracked else 2
    plan = list(checks(cms, output, full, schema=schema))
    with activity_lock(lock, timeout=timeout):
        versions = {t: version(t) for t in ("julia", "uv", "gfortran")}
    runner = Path(__file__).resolve()
    meta = dict(schema=schema, started=datetime.now(timezone.utc).isoformat(), full=full,
                threads=THREADS, jobs=jobs, output=str(output), python=sys.version,
                tools=versions, activity_lock=str(lock), admission_timeout_s=timeout,
                runner={str(p): digest(p) for p in (runner, runner.with_name("interface_scheduler.py"))},
                memory_estimates_B={c.name: memory_estimate(c) for c in plan},
                checks=[asdict(c) for c in plan],
                cms=repository(cms, ["Project.toml", "Manifest.toml", "src/**/*.jl", "test/**/*.jl",
                                     "examples/interfaces/*.jl", "examples/validation/soot_ozone_ref.py",
                                     "test/tools/plog_ref.py", "test/tools/plog_mech.yaml",
                                     *(["examples/validation/soot_ozone_ref.csv",
                                        "test/data/plog_ref_rates.csv"] if schema == 1 else [])]),
                host=repository(host, ["mechanisms/geoschem_*/*het*.yaml", "mechanisms/*/*hg.yaml",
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
    run_checks(plan, output, host, jobs, lock, timeout)
    artifacts = {str(p.relative_to(output)): digest(p) for p in sorted(output.rglob("*"))
                 if p.is_file() and p.name not in ("report.md", "report.json")}
    write_json(output / "checksums.json", artifacts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True, dest="action")
    start = sub.add_parser("run", help="start a fresh regression")
    start.add_argument("--cms", required=True, type=Path)
    start.add_argument("--output", required=True, type=Path)
    start.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1),
                       help="maximum parallel checks (default up to four, limited by available memory)")
    start.add_argument("--activity-lock", type=Path,
                       help="same lock file used exclusively by formal timing runs")
    start.add_argument("--admission-timeout", type=int, default=900,
                       help="maximum seconds waiting for admission while idle")
    start.add_argument("--host", type=Path, help="use another host checkout and its own report command")
    start.add_argument("--quick", action="store_true", help="run a partial check only")
    sub.add_parser("report", help="verify and rebuild offline").add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.action == "run":
        if args.jobs < 1:
            parser.error("--jobs must be positive")
        if args.admission_timeout < 1:
            parser.error("--admission-timeout must be positive")
        host = args.host.resolve() if args.host else HOST
        target = host / "tools/run_interface_regression.py"
        if not target.is_file():
            parser.error(f"missing host regression runner {target}")
        try:
            lock = args.activity_lock.resolve() if args.activity_lock else None
            run(args.cms.resolve(), output, not args.quick, args.jobs, host=host, lock=lock,
                timeout=args.admission_timeout)
            if host != HOST:
                return subprocess.run([sys.executable, "-B", target, "report", output], cwd=host).returncode
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            parser.error(str(exc))
    from interface_report import report
    return report(output)


if __name__ == "__main__":
    sys.exit(main())
