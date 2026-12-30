"""Compare SootOzone.main() output with the eight molecular-density reference cases."""

import argparse
import csv
import json
import math
from pathlib import Path

CONDITIONS = ("boundary", "ozone_ppb", "rh", "area_m_inv")
COVERAGE = ("theta_o3_60", "theta_h2o_60")
REMAINING = ("remaining_60", "remaining_600")
GAMMA = ("gamma_net_60", "gamma_net_600")
REFERENCE = (*CONDITIONS, "half_s", *COVERAGE, *REMAINING)
OUTPUT = ("kinetics", *REFERENCE, *GAMMA)
DRY = [("bath", ppb, 0, 0.001) for ppb in (100, 1000, 10000, 100000)]
WET = ("bath", 100, 0.25, 0.001)
CLOSED_WET = ("closed", 100, 0.25, 0.1)
CASES = {*DRY, WET, CLOSED_WET, ("bath", 30, 0.25, 0.001), ("closed", 100, 0, 0.001)}
SITE_AREA_CM2 = 1.7e-15
SLR1_CM2_PER_MOLECULE_S = 2.7e-17


def read_cases(path, columns):
    rows = {}
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream, strict=True)
        header = next((fields for fields in reader if len(fields) > 1), [])
        if tuple(header) != columns:
            raise ValueError(f"{path} lacks the expected CSV header")
        for fields in reader:
            row = dict(zip(columns, fields, strict=True))
            model = row.pop("kinetics", "explicit")
            boundary = row.pop("boundary")
            if model == "equilibrium":
                for name in (*COVERAGE, *GAMMA):
                    if row.pop(name) != "missing":
                        raise ValueError(f"equilibrium {name} must be missing")
            values = {name: float(value) for name, value in row.items()}
            if not all(map(math.isfinite, values.values())) or values["half_s"] <= 0:
                raise ValueError(f"{path} line {reader.line_num} contains invalid values")
            key = (model, (boundary, values["ozone_ppb"], values["rh"], values["area_m_inv"]))
            if key in rows:
                raise ValueError(f"{path} duplicate case {key}")
            rows[key] = values
    expected = {("explicit", case) for case in CASES}
    if columns == OUTPUT:
        expected.add(("equilibrium", DRY[0]))
    if rows.keys() != expected:
        raise ValueError(f"{path} missing {expected - rows.keys()}, extra {rows.keys() - expected}")
    return rows


def check(output, reference):
    actual = read_cases(output, OUTPUT)
    baseline = read_cases(reference, REFERENCE)
    max_half = max_fraction = 0.0
    for key, expected in baseline.items():
        observed = actual[key]
        relative = abs(observed["half_s"] - expected["half_s"]) / expected["half_s"]
        if relative > 1e-6:
            raise ValueError(f"{key} half_s relative error {relative} exceeds 1e-6")
        max_half = max(max_half, relative)
        for name in (*COVERAGE, *REMAINING):
            error = abs(observed[name] - expected[name])
            if error > 1e-6:
                raise ValueError(f"{key} {name} absolute error {error} exceeds 1e-6")
            max_fraction = max(max_fraction, error)

    dry = [actual["explicit", case] for case in DRY]
    t100, t1000, t10000, t100000 = (row["half_s"] for row in dry)
    limit = math.log(2) * SITE_AREA_CM2 / SLR1_CM2_PER_MOLECULE_S
    if not (t100 > t1000 > t10000 > t100000 > limit and t100000 <= 1.005 * limit):
        raise ValueError("dry half-lives fail the saturation limit")
    early, late = (dry[0][name] for name in GAMMA)
    if not 0 < late < early < 1e-3:
        raise ValueError("dry net uptake fails the aging check")

    equilibrium = actual["equilibrium", DRY[0]]
    rt = 8.31446261815324 * 298
    flux = 1e-3 * math.sqrt(rt / (2 * math.pi * 0.048)) * 101300 * 100e-9 / rt
    loading = flux * 10 * SITE_AREA_CM2 * 1e-4 * 6.02214076e23
    half = limit * (1 + loading) / loading
    if abs(equilibrium["half_s"] - half) > 1e-6 * half:
        raise ValueError("equilibrium half_s disagrees with the dry Langmuir solution")
    for name, seconds in zip(REMAINING, (60, 600)):
        if abs(equilibrium[name] - 2 ** (-seconds / half)) > 1e-6:
            raise ValueError(f"equilibrium {name} disagrees with first-order decay")

    return {
        "cases": len(baseline),
        "max_half_relative_error": max_half,
        "max_fraction_error": max_fraction,
        "dry_half_s": t100,
        "wet_half_s": actual["explicit", WET]["half_s"],
        "closed_wet_half_s": actual["explicit", CLOSED_WET]["half_s"],
        "equilibrium_half_s": equilibrium["half_s"],
        "saturation_limit_s": limit,
        "gamma_60": early,
        "gamma_600": late,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("julia_cli_log", type=Path)
    parser.add_argument("soot_reference_csv", type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(check(args.julia_cli_log, args.soot_reference_csv), allow_nan=False))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
