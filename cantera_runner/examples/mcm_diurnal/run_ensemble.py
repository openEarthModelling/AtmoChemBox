"""Reproduce the MCM diurnal ensemble and the separate single-core timing runs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil

from . import benchmark, build, continuous_timing, scenario

SEED = 20261208
N = 32
RANGES = {"O3": (20.0, 80.0), "NO": (0.05, 2.0), "NO2": (0.2, 5.0),
          "C5H8": (0.5, 8.0), "CO": (60.0, 200.0)}
TIMES = tuple(hour * 3600 for hour in (*range(1, 25), 48, 72))


def initial_conditions():
    """One random value per equal-width stratum, shuffled separately for each gas."""
    import numpy as np

    rng = np.random.default_rng(SEED)
    columns = {}
    for name, (low, high) in RANGES.items():
        columns[name] = low + (high - low) * ((rng.permutation(N) + rng.random(N)) / N)
    return {f"lhs-{i + 1:02}": {name: float(col[i]) for name, col in columns.items()} for i in range(N)}


def ensemble(output, mechanisms, workers=1):
    output.mkdir(parents=True)
    cases = initial_conditions()
    benchmark.dump_rows(output / "initial_conditions.csv", [
        {"case": case, **{f"{name}_ppbv": x for name, x in values.items()}}
        for case, values in cases.items()])
    settings = {
        **scenario.physical_settings(),
        "seed": SEED, "n_latin_hypercube": N, "sampled_bounds_ppbv": RANGES,
        "checkpoint_times_s": TIMES, "solar_grid_s": continuous_timing.SOLAR_STEP,
        "maximum_internal_step_s": scenario.CONTINUOUS_MAX_STEP,
        "rtol_and_atol_ppbv": benchmark.NORMAL,
        "mechanism_sha256": {name: sha256(path.read_bytes()).hexdigest() for name, path in mechanisms.items()},
    }
    (output / "settings.json").write_text(json.dumps(settings, indent=2) + "\n")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(run_pair, output, mechanisms, case, values) for case, values in cases.items()]
        for job in jobs:
            job.result()


def run_pair(output, mechanisms, case, values):
    from . import cantera_box

    args = (0, TIMES[-1], continuous_timing.SOLAR_STEP, *benchmark.NORMAL)
    kpp, atmo = output / case / "kpp", output / case / "atmo"
    kpp.mkdir(parents=True)
    atmo.mkdir()
    source = kpp / "input.txt"
    scenario.write_fortran_input(source, values, *args, checkpoints=TIMES)
    build.command([mechanisms["kpp"], source, kpp], kpp, "run.log")
    cantera_box.run(mechanisms["atmo"], atmo, *args, checkpoints=TIMES, initial=values)
    print(f"Completed {case}", flush=True)


def run(output, mechanisms, workers=1):
    ensemble(output / "ensemble", mechanisms, workers)
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    continuous_timing.run(output / "timing", mechanisms, 5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for this run")
    parser.add_argument("--kpp", default=os.getenv("KPP", "kpp"), help="KPP 3.5.0 executable")
    parser.add_argument("--workers", type=int, default=1, help="parallel concentration cases only")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    kpp = shutil.which(args.kpp)
    if not kpp or not shutil.which("gfortran"):
        parser.error("Set KPP to the KPP 3.5.0 executable and put gfortran on PATH")
    from . import cantera_box

    output = args.output.resolve()
    output.mkdir(parents=True)
    source = output / "source"
    build.stage(source)
    exe, _ = build.build_kpp(source, output / "kpp", Path(kpp))
    raw, _ = build.convert(source, output / "atmo")
    yaml = cantera_box.prepare_yaml(raw)
    benchmark.audit(exe, raw, yaml, source, output / "audit")
    run(output, {"kpp": exe, "atmo": yaml}, args.workers)


if __name__ == "__main__":
    main()
