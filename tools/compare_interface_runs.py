"""Check the three M9.1 full runs against their revisions and the original GEOS results."""

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from interface_report import evaluate
from interface_trajectories import DURATIONS

BASELINE = {"cms": "f19e6ebfbd7334ea313216260ab16faaddc676b6",
            "host": "749a22269dbddedbe4a227626bcd0b631262e5d3"}
CASES = ("legacy", "noise", "interfaces")


def archive(root):
    report = evaluate(root)
    if (report["profile"] != "full" or report["status"] != "PASS"
            or json.loads((root / "report.json").read_text()) != report):
        raise ValueError(f"{root} requires a passing full regression")
    if any(repo["dirty"] for repo in report["repositories"].values()):
        raise ValueError(f"{root} has uncommitted changes")
    meta = json.loads((root / "run.json").read_text())
    inputs = {k: v for k, v in meta["host"]["inputs"].items()
              if k.startswith(("mechanisms/", "kpp_reference_box/", "julia_runner/data/",
                               "origin_mechanisms/")) or k.endswith("sources.tsv")}
    heads = {k: meta[k]["head"] for k in BASELINE}
    return heads, inputs


def read_case(folder, seconds):
    path = folder / f"states_{seconds}.csv"
    with path.open() as stream:
        time, *names = stream.readline().strip().split(",")
        data = np.loadtxt(stream, delimiter=",")
    if (time != "t_s" or len(names) != 363 or len(set(names)) != 363
            or data.shape != (seconds // 60 + 1, 364)
            or not np.array_equal(data[:, 0], np.arange(0, seconds + 1, 60))
            or not np.isfinite(data).all()):
        raise ValueError(f"invalid concentrations or grid in {path}")
    states = pd.DataFrame(data[:, 1:], index=data[:, 0], columns=names).sort_index(axis=1)

    def series(kind, key, value, count):
        path = folder / f"{kind}_{seconds}.csv"
        table = pd.read_csv(path, converters={value: float})
        if (list(table) != [key, value] or len(table) != count or not table[key].is_unique
                or table[key].isna().any() or not np.isfinite(table[value]).all()):
            raise ValueError(f"invalid {kind} in {path}")
        return table.set_index(key)[value].sort_index()

    flux = series("flux", "yaml_index", "integral_mol_m3", 123)
    fields = {"states": states, "flux": flux.to_frame(seconds).T}
    if folder.parent.name == "bath":
        withdrawn = series("withdrawals", "species", "withdrawn_mol_m3", 9)
        fields["withdrawals"] = withdrawn.to_frame(seconds).T
    budget = {}
    for species, j in (("SALAAL", 1), ("SALCAL", 4)):
        demand = 2 * flux[j] + flux[j + 1] + flux[j + 2]
        loss = states[species].iloc[0] - states[species].iloc[-1]
        if (demand <= 0 or loss <= 0 or states[species].iloc[1:].max() * 6.02214076e17 >= 1
                or folder.parent.name == "native" and abs(demand - loss) > 1e-3 * loss):
            raise ValueError(f"invalid {species} balance in {path}")
        budget[species] = [demand, loss, demand - loss]
    fields["alkalinity"] = pd.DataFrame(budget, index=["demand", "loss", "residual"])
    return fields


def worst(field, baseline, candidate, case):
    expected = baseline[case]
    for frame in (*baseline.values(), candidate):
        if not frame.columns.equals(expected.columns) or not frame.index.equals(expected.index):
            raise ValueError(f"mismatched {field} identities or samples")
    noise = (baseline["legacy"] - baseline["noise"]).abs().max()
    if field == "states":
        scale = baseline["legacy"].abs().max()
        limit = np.maximum(1e-11, np.maximum(1e-5 * scale, 5 * noise))
    else:
        limit = np.maximum(1e-5 * expected.abs().max(), 5 * noise)
    error = (candidate - expected).abs()
    if not np.isfinite(error.values).all() or not np.isfinite(limit.values).all():
        raise ValueError(f"nonfinite {field} comparison")
    peak = error.max()
    ratio = (peak / limit).fillna(0.0)
    key = ratio.idxmax()
    sample = error[key].idxmax()
    return dict(count=len(limit), name=str(key), sample=str(sample),
                expected=float(expected.loc[sample, key]), actual=float(candidate.loc[sample, key]),
                error=float(peak[key]), limit=float(limit[key]),
                ratio=float(ratio[key]) if np.isfinite(ratio[key]) else None,
                passed=bool((peak <= limit).all()))


def verify_revisions(heads, host, cms):
    expected = (BASELINE, dict(host=host, cms=BASELINE["cms"]), dict(host=host, cms=cms))
    if (not all(re.fullmatch("[a-f0-9]{40}", sha) for sha in (host, cms))
            or host == BASELINE["host"] or cms == BASELINE["cms"] or heads != expected):
        raise ValueError(f"unexpected M9.1 revisions: expected {expected}, found {heads}")


def compare(original, adapted, candidate, host, cms):
    heads, inputs = zip(*(archive(root) for root in (original, adapted, candidate)))
    verify_revisions(heads, host, cms)
    if not inputs[0] or not inputs[0] == inputs[1] == inputs[2]:
        raise ValueError("missing or changed physical inputs")
    adapted_checks = compare_cases(original, adapted)
    candidate_checks = compare_cases(original, candidate)
    passed = all(item["passed"] for item in adapted_checks + candidate_checks)
    return dict(status="PASS" if passed else "FAIL", units="mol/m³", baseline=heads[0],
                adapted=dict(revisions=heads[1], checks=adapted_checks),
                candidate=dict(revisions=heads[2], checks=candidate_checks))


def compare_cases(original, candidate):
    checks = []
    for variant in ("bath", "native"):
        for seconds in DURATIONS:
            def channels(root):
                frame = pd.read_csv(root / variant / f"integrals_{seconds}.csv")
                return frame.set_index("yaml_index")[["source", "batch"]].sort_index()

            mapping = channels(original)
            if not mapping.equals(channels(candidate)):
                raise ValueError(f"changed {variant} source assignments")
            frozen = {side: read_case(original / variant / side, seconds) for side in CASES}
            for side in CASES:
                current = read_case(candidate / variant / side, seconds)
                if not current["flux"].columns.equals(mapping.index):
                    raise ValueError(f"unexpected {variant} channels")
                for field, values in current.items():
                    baseline = {key: frames[field] for key, frames in frozen.items()}
                    checks.append(dict(variant=variant, seconds=seconds, case=side, field=field,
                                       **worst(field, baseline, values, side)))
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("adapted", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--host-sha", required=True)
    parser.add_argument("--cms-sha", required=True)
    args = parser.parse_args()
    try:
        result = compare(args.original.resolve(), args.adapted.resolve(), args.candidate.resolve(),
                         args.host_sha, args.cms_sha)
    except (KeyError, OSError, ValueError, TypeError) as exc:
        result = dict(status="FAIL", reason=str(exc))
    print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
    raise SystemExit(result["status"] != "PASS")
