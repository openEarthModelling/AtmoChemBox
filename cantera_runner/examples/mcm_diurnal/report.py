"""Read solver checkpoints in wet ppbv. No compiler or chemical runtime needed."""

from math import isfinite
from statistics import median

from . import benchmark, continuous_timing, run_ensemble, scenario

PLOT_TIMES = (10800, 32400, 54000, 75600)


def read_checkpoints(path, times):
    rows = benchmark.read_rows(path)
    if tuple(int(row["time_s"]) for row in rows) != times:
        raise ValueError(f"Unexpected checkpoint times in {path}")
    return rows


def figure_tables(ensemble):
    """Read both trajectories and sum individual isomers before taking differences."""
    initial = benchmark.read_rows(ensemble / "initial_conditions.csv")
    if [row["case"] for row in initial] != [f"lhs-{i:02}" for i in range(1, run_ensemble.N + 1)]:
        raise ValueError("Expected 32 distinct Latin hypercube samples in case order")
    pairs = []
    for sample in initial:
        case = sample["case"]
        kpp, atmo = [read_checkpoints(ensemble / case / engine / "checkpoint_states.csv",
                                      run_ensemble.TIMES) for engine in benchmark.SORTED_ENGINES]
        for left, right in zip(kpp, atmo):
            time = int(left["time_s"])
            if time not in PLOT_TIMES:
                continue
            for species, members in scenario.TARGETS.items():
                x, y = (sum(float(row[key]) for key in members) for row in (left, right))
                if not (isfinite(x) and isfinite(y)):
                    raise ValueError(f"Nonfinite concentration for {case} {time} {species}")
                pairs.append(dict(case=case, time_s=time, species=species,
                                  kpp_ppbv=x, atmo_ppbv=y, delta_ppbv=y - x))
    return initial, pairs


def day_one_seconds(timing):
    """First checkpoint per continuous run. Wall times vary between machines."""
    times = tuple(day * scenario.DAY for day in continuous_timing.DAYS)
    results = {}
    for engine in benchmark.SORTED_ENGINES:
        samples = []
        for trial in range(1, 6):
            path = timing / f"{trial}-{engine}" / "checkpoints.csv"
            seconds = [float(row["integration_s"]) for row in read_checkpoints(path, times)]
            if not all(isfinite(b) and b > a for a, b in zip([0, *seconds], seconds)):
                raise ValueError(f"Invalid cumulative wall time in {path}")
            samples.append(seconds[0])
        results[engine] = median(samples)
    return results
