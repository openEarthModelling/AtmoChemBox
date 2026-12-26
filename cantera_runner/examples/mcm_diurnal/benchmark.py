"""Run the two solvers and check the MCM rates at matched states."""

import csv
import os
import re
import sys
from time import perf_counter

from . import build, scenario

NORMAL = (1e-10, 1e-9)
TRAJECTORY_LIMIT = 1e-3
FLUX_LIMIT = 5e-4
SORTED_ENGINES = ("kpp", "atmo")


def dump_rows(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_rows(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def run_model(engine, mechanism, out, step, tolerances=NORMAL, end=scenario.DAY, *, checkpoints=()):
    started = perf_counter()
    out.mkdir()
    if engine == "kpp":
        inputs = out / "input.txt"
        scenario.write_fortran_input(inputs, scenario.INITIAL, 0, end, step, *tolerances, checkpoints=checkpoints)
        build.command([mechanism, inputs, out], out, "run.log")
    else:
        package = __package__ + ".cantera_box"
        build.command([sys.executable, "-m", package, mechanism, out, "0", str(end),
                       str(step), *map(str, tolerances), *map(str, checkpoints)], out, "run.log",
                      {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, (str(build.ROOT), os.environ.get("PYTHONPATH"))))})
    elapsed = perf_counter() - started
    return {"engine": engine, "full_s": elapsed,
            **{key: float(value) for key, value in read_rows(out / "solver.csv")[0].items()}}


def audit(kpp, raw_yaml, corrected_yaml, source, out):
    import numpy as np
    from . import cantera_box as atmo

    out.mkdir()
    gases = {name: atmo.load(path) for name, path in (("raw", raw_yaml), ("corrected", corrected_yaml))}
    rates, rhs, photolysis = [], [], []
    constants = (source / build.CONSTANTS).read_text()
    slots = {name: (int(slot), int(channel)) for name, slot, channel in re.findall(
        r"INTEGER, PARAMETER :: (J_\w+)\s*=\s*(\d+) ! MCM J=\s*(\d+)", constants)}
    params = {name: tuple(map(float, (l, m, n))) for name, l, m, n in re.findall(
        r"J\((J_\w+)\)\s*=\s*([\d.E+-]+)\*\(cos\(zenith\)\*\*([\d.]+)\)\*exp\(-([\d.]+)", constants)}
    if slots.keys() != params.keys():
        raise ValueError("Inconsistent MCM photolysis metadata")
    for label, seconds, state in (("predawn", 18000, scenario.INITIAL), ("dawn", 21660, scenario.DAYTIME),
                                  ("noon", 43200, scenario.DAYTIME), ("dusk", 64740, scenario.DAYTIME),
                                  ("night", 68400, scenario.DAYTIME)):
        local = out / label
        local.mkdir()
        settings = local / "input.txt"
        scenario.write_fortran_input(settings, state, seconds, seconds, 60, *NORMAL)
        build.command([kpp, settings, local], local, "kpp.log")
        kpp_rates = {int(r["reaction"]): float(r["flux_cgs"]) for r in read_rows(local / "rates.csv")}
        kpp_rhs = {r["species"]: float(r["rhs_cgs"]) for r in read_rows(local / "rhs.csv")}
        kpp_j = {int(r["slot"]): float(r["j_s1"]) for r in read_rows(local / "photolysis.csv")}
        if set(kpp_j) != {slot for slot, _ in slots.values()}:
            raise ValueError("KPP photolysis slots differ from the source table")
        data = atmo.custom_rates.ZenithAnglePhotolysisData()
        angle = scenario.zenith(seconds)
        atmo.ConcentrationBox.set_zenith(angle)
        data.update(gases["raw"][0])
        for name, (slot, channel) in slots.items():
            rate = atmo.custom_rates.ZenithAnglePhotolysisRate()
            rate.l, rate.m, rate.n = params[name]
            rate.conversion_factor = 1.0
            value = rate.eval(data)
            photolysis.append({"case": label, "time_s": seconds, "channel": channel, "slot": slot,
                               "name": name, "kpp_s-1": kpp_j[slot], "atmo_s-1": value})
        for model, (gas, tags) in gases.items():
            box = atmo.ConcentrationBox(gas, state)
            box.set_zenith(angle)
            if set(tags) != set(kpp_rates) or set(box.names) != set(kpp_rhs):
                raise ValueError("Mechanism reaction tags or active species differ")
            factor = atmo.ct.avogadro * 1e-6
            flux = np.bincount(tags, gas.net_rates_of_progress * factor)
            for tag, value in kpp_rates.items():
                rates.append({"case": label, "yaml": model, "tag": tag, "kpp_cgs": value,
                              "atmo_cgs": flux[tag], "relative_error": abs(flux[tag]-value)/max(1, abs(value))})
            for name, value in zip(box.names, gas.net_production_rates[box.active] * factor):
                rhs.append({"case": label, "yaml": model, "species": name,
                            "kpp_cgs": kpp_rhs[name], "atmo_cgs": value})
    for file, rows in (("flux.csv", rates), ("rhs.csv", rhs), ("photolysis.csv", photolysis)):
        dump_rows(out / file, rows)
    worst = max(row["relative_error"] for row in rates if row["yaml"] == "corrected")
    if worst > FLUX_LIMIT:
        raise RuntimeError(f"Corrected fluxes exceed the gate ({worst:.3g} > {FLUX_LIMIT:.3g})")
    if any(abs(row["kpp_s-1"] - row["atmo_s-1"]) > 5e-7 * max(1e-8, row["atmo_s-1"])
           for row in photolysis):
        raise RuntimeError("Photolysis values exceed the gate")
    return worst


def trajectories(file):
    import numpy as np

    rows = read_rows(file)
    times = np.array([int(row["time_s"]) for row in rows])
    values = np.array([[sum(float(row[s]) for s in species) for species in scenario.TARGETS.values()]
                       for row in rows])
    return times, values


def compare(first, second):
    import numpy as np

    times, a = trajectories(first)
    other_times, b = trajectories(second)
    if not np.array_equal(times, other_times):
        raise ValueError("Trajectory output times differ")
    rows = []
    for i, name in enumerate(scenario.TARGETS):
        err = abs(a[:, i] - b[:, i]).max()
        peak_a = np.argmax(a[:, i])
        peak_b = np.argmax(b[:, i])
        rows.append({"species": name, "max_abs_ppbv": err, "relative_to_peak": err / max(1e-6, b[peak_b, i]),
                     "peak_delta_ppbv": a[peak_a, i] - b[peak_b, i],
                     "peak_time_delta_s": times[peak_a] - times[peak_b]})
    return rows
