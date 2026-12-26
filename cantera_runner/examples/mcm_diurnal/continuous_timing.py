"""Measure cumulative single-core integration with all output deferred."""

import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
from statistics import median

from . import benchmark, scenario

DAYS = (1, 2, 3, 5, 7, 10, 14, 21, 30)
SOLAR_STEP = 60


def run(output, mechanisms, repeats):
    output.mkdir(parents=True)
    targets = tuple(day * scenario.DAY for day in DAYS)
    durations, timings, agreement = [], [], []
    for trial in range(1, repeats + 1):
        paths = {}
        for engine in benchmark.SORTED_ENGINES:
            directory = output / f"{trial}-{engine}"
            paths[engine] = directory
            duration = benchmark.run_model(engine, mechanisms[engine], directory, SOLAR_STEP,
                                           end=targets[-1], checkpoints=targets)
            durations.append({"trial": trial, "steps": "", **duration})
            marks = benchmark.read_rows(directory / "checkpoints.csv")
            if tuple(int(mark["time_s"]) for mark in marks) != targets:
                raise ValueError(f"Unexpected {engine} timing checkpoints in trial {trial}")
            seconds = [float(mark["integration_s"]) for mark in marks]
            if (any(b <= a for a, b in zip(seconds, seconds[1:]))
                    or not math.isclose(seconds[-1], duration["integration_s"], rel_tol=1e-12)):
                raise ValueError(f"Inconsistent {engine} elapsed times in trial {trial}")
            states = benchmark.read_rows(directory / "states.csv")
            checkpoints = benchmark.read_rows(directory / "checkpoint_states.csv")
            if (len(states) != 1 or tuple(int(row["time_s"]) for row in checkpoints) != targets
                    or states[0] != checkpoints[-1]
                    or any(not math.isfinite(float(row[name])) for row in checkpoints for name in scenario.MONITORS)):
                raise ValueError(f"Inconsistent {engine} state output in trial {trial}")
            timings.extend({"trial": trial, "engine": engine, "day": day, "steps": "", **mark}
                           for day, mark in zip(DAYS, marks))
            benchmark.dump_rows(output / "run_times.csv", durations)
            benchmark.dump_rows(output / "trials.csv", timings)
            print(f"Trial {trial} {engine}, {DAYS[-1]} simulated days in {seconds[-1]:.3f} s", flush=True)
        deltas = benchmark.compare(paths["atmo"] / "checkpoint_states.csv", paths["kpp"] / "checkpoint_states.csv")
        agreement.extend({"trial": trial, **row} for row in deltas)
        benchmark.dump_rows(output / "checkpoint_agreement.csv", agreement)
        if max(row["relative_to_peak"] for row in deltas) > benchmark.TRAJECTORY_LIMIT:
            raise RuntimeError(f"Checkpoint states exceed the cross-engine tolerance in trial {trial}")

    summary = []
    for day in DAYS:
        for engine in benchmark.SORTED_ENGINES:
            samples = [float(row["integration_s"]) for row in timings if row["day"] == day and row["engine"] == engine]
            summary.append({"day": day, "engine": engine, "n": len(samples), "median_s": median(samples),
                            "min_s": min(samples), "max_s": max(samples)})
    benchmark.dump_rows(output / "summary.csv", summary)
    manifest = {**scenario.physical_settings(), "initial_ppbv": scenario.INITIAL, "days": DAYS,
                "solar_grid_s": SOLAR_STEP, "maximum_internal_step_s": scenario.CONTINUOUS_MAX_STEP,
                "rtol_and_atol_ppbv": benchmark.NORMAL, "affinity": sorted(os.sched_getaffinity(0)), "trials": repeats,
                "mechanisms": {engine: {"sha256": sha256(path.read_bytes()).hexdigest()}
                               for engine, path in mechanisms.items()}}
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--kpp-box", type=Path, required=True)
    parser.add_argument("--yaml", type=Path, required=True)
    parser.add_argument("--core", type=int, default=min(os.sched_getaffinity(0)))
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 5:
        parser.error("At least five trials per route are required")
    os.sched_setaffinity(0, {args.core})
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[variable] = "1"
    run(args.output.resolve(), {"kpp": args.kpp_box.resolve(), "atmo": args.yaml.resolve()}, args.repeats)


if __name__ == "__main__":
    main()
