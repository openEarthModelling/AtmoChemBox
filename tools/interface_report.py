"""Evaluate captured regression evidence without executing the recorded commands."""

import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from interface_trajectories import check_trajectory, trajectory_summary
from run_interface_regression import (PYTEST_FILES, REFERENCE_FILES, checks, digest, publish,
                                      require_reference, write_json)

# timed_include prints to stderr, which may land between a Julia summary header and its counts.
TIMING = re.compile(r"(?m)^(?:Running test/[\w/.-]+\.jl|Elapsed test/[\w/.-]+\.jl \d+(?:\.\d+)? s)\n")
SUMMARY = re.compile(r"Test Summary:.*?\|\s+Pass\s+Total\s+Time\n"
                     r"(?:[┌│└].*\n)*"
                     r"(.*?)\s*\|\s+(\d+)\s+(\d+)\s+")
FULLCHEM = {"geoschem_fullchem_het", "geoschem_fullchem_het_1480", "geoschem_fullchem_het_1480_unstripped"}


def julia_tests(name, log, full):
    rows = SUMMARY.findall(TIMING.sub("", log))
    if not rows or len(rows) != log.count("Test Summary:"):
        raise ValueError("missing or incomplete Julia test summaries")
    if any(int(passed) == 0 or passed != total for _, passed, total in rows):
        raise ValueError("empty or unsuccessful Julia test set")
    labels = "\n".join(label for label, _, _ in rows)
    if name == "interfaces":
        expected = {f"C{i}" for i in range(11)} | {"C7b", "CT1", "CT2"}
        missing = expected - set(re.findall(r"\bCT?\d+b?\b", labels))
        if missing:
            raise ValueError(f"missing acceptance cases {sorted(missing)}")
        for label in ("Closed hydrogen", "Two aerosol sizes", "Soot oxidation"):
            if label not in labels:
                raise ValueError("missing test set " + label)
    if name == "package" and "Testing ChemMechSim tests passed" not in log:
        raise ValueError("Pkg.test did not complete")
    if name == "r784" and ("R784.c1" not in labels or (full and "Compiled fullchem" not in labels)):
        raise ValueError("incomplete R784 checks")
    if name in ("sources", "uptake", "volume") and not FULLCHEM <= set(labels.split()):
        raise ValueError("missing fullchem variant")
    if name == "box" and (labels.count("Fullchem box") != 2 or
                          any(f'"{variant}"' not in log for variant in FULLCHEM if "1480" in variant)):
        raise ValueError("missing 14.8.0 box run")
    return sum(int(passed) for _, passed, _ in rows)


def python_tests(path):
    suites = ET.parse(path).findall("testsuite")
    count = sum(int(s.attrib["tests"]) for s in suites)
    if not count or any(int(s.attrib[k]) for s in suites for k in ("errors", "failures", "skipped")):
        raise ValueError("empty, failed or skipped pytest cases")
    cases = [t for s in suites for t in s.iter("testcase")]
    files = {part for t in cases for part in t.attrib["classname"].split(".")}
    if len(cases) != count or not all("test_" + name in files for name in PYTEST_FILES):
        raise ValueError("incomplete pytest coverage")
    return count


def kpp_peaks(log):
    peaks = {}
    for name in ("old_kpp", "new_kpp", "new_old", "new_matched"):
        values = [float(x) for x in re.findall(rf"\b{name}\.peak = (\S+)", log)]
        if len(values) != 16 or any(x < 0 or not math.isfinite(x) for x in values):
            raise ValueError(f"incomplete KPP comparisons for {name}")
        peaks[name] = max(values)
    if max(peaks["new_old"], peaks["new_matched"]) > 1e-10:
        raise ValueError("same-state comparison exceeds tolerance")
    return peaks


def observations(root, name, log, full):
    if name == "environment":
        version = next((s for s in log.splitlines() if s.startswith("Julia ")), "")
        if ", ChemMechSim " not in version:
            raise ValueError("missing Julia or ChemMechSim version")
        return dict(version=version)
    if name == "python":
        return dict(passed=python_tests(root / "pytest.xml"))
    if name in ("soot-accuracy", "soot-independent"):
        metrics = json.loads(log)
        required = {"cases", "max_half_relative_error", "max_fraction_error", "dry_half_s",
                    "wet_half_s", "closed_wet_half_s", "equilibrium_half_s", "saturation_limit_s",
                    "gamma_60", "gamma_600"}
        if not isinstance(metrics, dict) or metrics.keys() != required:
            raise ValueError("incomplete soot result fields")
        if metrics["cases"] != 8 or not all(math.isfinite(x) for x in metrics.values()):
            raise ValueError("incomplete soot results")
        if not all(0 <= metrics[k] <= 1e-6 for k in ("max_half_relative_error", "max_fraction_error")):
            raise ValueError("soot comparison exceeds tolerance")
        return dict(soot=metrics)
    if name == "soot":
        if "kinetics,boundary,ozone_ppb," not in log:
            raise ValueError("missing soot output")
        return {}
    if name in REFERENCE_FILES:
        require_reference(root, name)
        return {}
    if name == "trajectories":
        return dict(comparisons=trajectory_summary(root))
    if name.startswith(("bath-", "native-")):
        check_trajectory(root, name, log)
        return {}
    evidence = dict(passed=julia_tests(name, log, full))
    if name == "kpp":
        evidence["peaks"] = kpp_peaks(log)
    return evidence


def evaluate(root):
    recorded = json.loads((root / "checksums.json").read_text())
    if not isinstance(recorded, dict) or "run.json" not in recorded:
        raise ValueError("missing run metadata checksum")
    for pattern in ("*.csv", "*.xml", "*.log"):
        for artifact in root.rglob(pattern):
            if artifact.is_file() and str(artifact.relative_to(root)) not in recorded:
                raise ValueError(f"unrecorded evidence {artifact.name}")
    for path, expected in recorded.items():
        file = (root / path).resolve()
        if not file.is_relative_to(root) or not file.is_file() or digest(file) != expected:
            raise ValueError(f"missing or modified artifact {path}")
    meta = json.loads((root / "run.json").read_text())
    schema = meta["schema"]
    if type(schema) is not int or schema not in (1, 2) or type(meta["full"]) is not bool:
        raise ValueError("unrecognized regression plan")
    full = meta["full"]
    plan = list(checks(Path(meta["cms"]["path"]), Path(meta["output"]), full, schema=schema))
    if len(meta["checks"]) != len(plan):
        raise ValueError("run does not contain the expected checks")
    for expected, actual in zip(plan, meta["checks"]):
        if (actual["name"], actual["milestone"], actual["requires"]) != (
                expected.name, expected.milestone, list(expected.requires)):
            raise ValueError(f"invalid check {expected.name}")
        for flag in ("--fortran", "--box", "--tight"):
            if (flag in expected.command) != (flag in actual["command"]):
                raise ValueError(f"unexpected {flag} setting in {expected.name}")
        if "--backend" in expected.command and expected.command != actual["command"]:
            raise ValueError(f"unexpected trajectory invocation for {expected.name}")
        if schema == 2 and (expected.name in REFERENCE_FILES or expected.name == "soot-accuracy"):
            if expected.command[1:] != actual["command"][1:]:
                raise ValueError(f"unexpected reference path for {expected.name}")
    results = {}
    for check in plan:
        name = check.name
        result = results[name] = dict(milestone=check.milestone, status="FAIL")
        if f"{name}.json" not in recorded:
            blocked = [n for n in ("environment", *check.requires)
                       if n != name and results[n]["status"] != "PASS"]
            result.update(status="NOT RUN", reason="blocked by " + ", ".join(blocked)
                          if blocked else "no completion record")
            continue
        try:
            receipt = json.loads((root / f"{name}.json").read_text())
            result["exit"] = receipt["exit"]
            if type(receipt["exit"]) is not int or receipt["exit"] != 0:
                raise ValueError(f"exit {receipt['exit']}")
            if receipt["sha256"] != recorded[f"{name}.log"]:
                raise ValueError("log checksum mismatch")
            log = (root / f"{name}.log").read_text()
            result.update(observations(root, name, log, full), status="PASS")
        except (KeyError, ValueError, OSError, TypeError, OverflowError, ET.ParseError) as exc:
            result["reason"] = str(exc)
    stages = {}
    for stage in ("M1", "M2", "M3", "M4"):
        outcomes = [r["status"] for r in results.values() if stage in r["milestone"].split()]
        stages[stage] = next(status for status in ("FAIL", "NOT RUN", "PASS") if status in outcomes)
    ok = all(r["status"] == "PASS" for r in results.values())
    return dict(status="PASS" if ok else "FAIL", profile="full" if full else "quick", stages=stages,
                started=meta["started"], checks=results,
                repositories={key: dict(head=meta[key]["head"], dirty=bool(meta[key]["status"]))
                              for key in ("cms", "host")})


def markdown(result):
    full = result["profile"] == "full"
    scope = {"full": "Full regression", "quick": "Quick checks only"}.get(result["profile"], "Invalid evidence")
    rows = [f"# M1 to M4 · {scope} · {result['status']}", ""]
    if "error" in result:
        return "\n".join(rows + [result["error"], ""])
    results = result["checks"]
    rows += [f"Started {result['started']}. {results['environment'].get('version', '')}", ""]
    for repo, info in result["repositories"].items():
        state = "local changes" if info["dirty"] else "clean"
        rows.append(f"* {repo} `{info['head']}` ({state})")
    rows += ["", "See [run.json](run.json) for exact commands, working trees, inputs and versions.",
             "The package suite includes the interface tests. Counts overlap.", ""]
    if not full:
        omitted = "PLOG reference generation" if "radau" in results else "reference regeneration"
        rows += ["Partial coverage only. This omits the package suite, compiled Fortran, Hg, "
                 "rate and environment suites, full box and trajectory runs, Python tests "
                 f"and {omitted}.", ""]
    rows += ["## Selected checks by stage", ""]
    for stage, title in (("M1", "Gas compatibility, wall chemistry and CT2"),
                         ("M2", "Surface physics, CT1, aerosols and R784"),
                         ("M3", "GEOS-Chem host chemistry"),
                         ("M4", "Soot oxidation, site saturation and aging")):
        rows.append(f"* {stage} · {result['stages'][stage]} · {title}")
    rows.append("")
    rows += ["| Stage | Check | Result | Passed tests | Details |",
             "|---|---|---|---:|---|"]
    for name, check in results.items():
        label = name if check["status"] == "NOT RUN" else f"[{name}]({name}.log)"
        rows.append(f"| {check['milestone']} | {label} | {check['status']} | "
                    f"{check.get('passed', '')} | {check.get('reason', '')} |")
    if comparisons := results.get("trajectories", {}).get("comparisons"):
        rows += ["", "## M3 · Fullchem 14.8.0 depletion", "",
                 "Each row compares 363 species and records 123 channel integrals. "
                 "The maximum absolute error per species must stay within "
                 "max(10⁻⁵ × legacy peak magnitude, 10⁻¹¹ mol/m³, 5 × legacy solver noise).",
                 "", "| Variant | Seconds | Worst species | Error / limit | Flux |",
                 "|---|---:|---|---:|---|"]
        for item in comparisons:
            v, s = item["variant"], item["seconds"]
            rows.append(f"| {v} | [{s}]({v}/metrics_{s}.csv) | {item['worst_species']} | "
                        f"{item['max_ratio']:.6g} | [Integrals]({v}/integrals_{s}.csv) |")
        rows += ["", "The bath case uses external co-reactants. The native case evolves them in the ODE. "
                 "See [KPP](kpp.log) for the original and aligned same-state differences.", ""]
    if peaks := results.get("kpp", {}).get("peaks"):
        rows += ["", "## M3 · KPP same-state checks", "",
                 "Peak relative differences over the two variants, four states, reaction progress "
                 "and net sources. The 10⁻¹⁰ limit applies to the last two comparisons. "
                 "Both Julia paths must have the same outliers against unadjusted KPP.", "",
                 f"* Legacy versus KPP {peaks['old_kpp']:.6g}",
                 f"* Interfaces versus KPP {peaks['new_kpp']:.6g}",
                 f"* Interfaces versus legacy {peaks['new_old']:.6g}",
                 f"* Interfaces versus aligned KPP {peaks['new_matched']:.6g}"]
    if soot := results["soot-accuracy"].get("soot"):
        rows += ["", "## M4 · Soot oxidation", "",
                 f"Eight cases. Maximum relative half-life error {soot['max_half_relative_error']:.3g}. "
                 f"Maximum absolute fraction error {soot['max_fraction_error']:.3g}. Both limits are 10⁻⁶.",
                 "", "At 100 ppb the dry, humid and humid closed-box half-lives in seconds are "
                 f"{soot['dry_half_s']:.2f}, {soot['wet_half_s']:.2f} and {soot['closed_wet_half_s']:.2f}. "
                 f"The dry equilibrium estimate is {soot['equilibrium_half_s']:.2f} s. "
                 f"The saturation bound is {soot['saturation_limit_s']:.2f} s.",
                 "", f"Dry net uptake falls from {soot['gamma_60']:.3g} at 60 s to "
                 f"{soot['gamma_600']:.3g} at 600 s. The [paper](https://doi.org/10.5194/acp-9-9571-2009) "
                 "reports 188 s at 25% RH. This difference remains unexplained. "
                 "The model assumes a saturation vapor pressure of 3150 Pa and tracks BaP and ozone "
                 "equivalents only. Product composition remains unknown."]
    if independent := results.get("soot-independent", {}).get("soot"):
        rows += ["", "The independently [regenerated reference](soot_ozone_ref.csv) gives "
                 f"maximum errors of {independent['max_half_relative_error']:.3g} for half-life "
                 f"and {independent['max_fraction_error']:.3g} for fractions."]
    elif "radau" in results and "soot-independent" not in results and soot:
        rows += ["", "The interface tests and CLI comparison share the "
                 "[SciPy reference](soot_ozone_ref.csv) generated for this run."]
    rows += ["", "## Scope", "",
             "M1 and M2 include C0 through C10, C7b, CT1 and CT2 using offline Cantera values. "
             "M3 covers the selected frozen mechanisms. Fullchem 14.5.0 has no four-day validation "
             "here. Hg coverage in the full run uses a 30-minute box with photolysis off. "
             "Performance qualification is separate. No defaults change.", ""]
    return "\n".join(rows)


def report(root):
    try:
        run = json.loads((root / "run.json").read_text())
        recognized = isinstance(run, dict) and {"schema", "cms", "host", "checks", "full"} <= run.keys()
    except (OSError, ValueError):
        recognized = False
    if not recognized:
        try:
            previous = json.loads((root / "report.json").read_text())
            archive = json.loads((root / "checksums.json").read_text())
            recognized = (set(previous["stages"]) == {"M1", "M2", "M3", "M4"}
                          and {"run.json", "environment.log", "r784.log", "soot-accuracy.log"} <= set(archive))
        except (OSError, ValueError, TypeError, KeyError):
            recognized = False
    if not recognized:
        print("Expected an M5 regression directory with run.json")
        return 2
    try:
        result = evaluate(root)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        result = dict(status="FAIL", profile="unknown", error=str(exc))
    write_json(root / "report.json", result)
    publish(root / "report.md", markdown(result))
    print(result["status"], result["profile"], root / "report.md")
    return int(result["status"] != "PASS")
