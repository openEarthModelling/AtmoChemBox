#!/usr/bin/env python
"""N-conservation ledger for the geoschem_fullchem_tuvx 4-day diurnal box.

Motivation (2026-10-29): the pre-re-freeze mechanism LOST/created nitrogen.
The writer's catalyst->three-body workaround deleted the regenerated species
of asymmetric recycle rows wholesale (``ICNOO + NO => 0.67 ICNOO + ...``
became ``NO + M => 0.231 PROPNN + NO2 + 0.099 ETHLN + M``), creating 0.33 N
per event with no sink; the closed 4-day box grew REACTIVE nitrogen ~151x
(HNO3 +79 ppb at 24 h).  The re-freeze (engine dialect ``chemmechsim``)
keeps every equation verbatim, so the box must now conserve nitrogen to
solver tolerance.

The gate is ABSOLUTE ppb-N over the TOTAL N pool, because GEOS-Chem's own
equation set is not exactly N-conserving: the L* diagnostic trackers
(LISOPNO3 above all) double-count nitrogen by design — each ISOP + NO3
event deposits one N in the real organic-nitrate product AND one in the
tracker, so a healthy 4-day box drifts ~+1 ppb-N (measured: +0.95 ppb, 96%
of it LISOPNO3).  Relative gates fail here in both directions: total-N
relative drift is bath-diluted by N2 (1.56e9 ppb-N base hides a 0.95 ppb
drift as 6e-10), and reactive-N relative drift turns the ~1 ppb diagnostic
drift into an apparent 32% violation.  GATE = 5 ppb-N separates the
diagnostic level (~1 ppb/4 d) from the bug it must catch (+454 ppb at the
151x runaway; HNO3 +79 ppb at 24 h) by ~90x in both directions.

N counts per species come from GEOS-Chem's official species database
(v14.5.0, ``run/shared/species_database.yml``, ``Formula`` fields — the same
release as the frozen KPP extract), parsed with ruamel (anchor/merge-key
layout), plus a small curated fallback for database entries that carry no
Formula (the organic-nitrate family) and converter-synthetic names.  A
species unresolved by BOTH is a hard failure — silently dropping an
N-bearing column would produce an unconditionally passing audit.

box_states_diurnal.csv columns are mol/m^3 (wrf_box.jl writes raw sol.u;
C_AIR = P0/(R_GAS*T0) = 40.902 mol/m^3 at 298 K, 1 atm).

Usage:
  python scripts/audit_geoschem_n_ledger.py [box_states_diurnal.csv ...]

Defaults to the repo's geoschem_fullchem_tuvx output; extra paths (e.g. the
pre-fix backup) are audited with the same map for comparison.  Exit 0 iff
every file's |total-N drift| stays under GATE and no species is unresolved;
NaN anywhere in a ledger column is a failure (it hides drift).
"""

from __future__ import annotations

import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
DEFAULT_DB = os.path.join(REPO, "origin_mechanisms", "geoschem_14.5.0",
                          "species_database.yml")
DEFAULT_BOX = os.path.join(REPO, "julia_runner", "output", "data",
                           "geoschem_fullchem_tuvx", "box_states_diurnal.csv")

# wrf_box.jl constants: P0=101325 Pa, R_GAS=8.314, T0=298 K
C_AIR = 101325.0 / (8.314 * 298.0)      # mol/m^3 -> ppb factor
# Absolute gate on |total N(t) - N(0)| in ppb-N: the mechanism's own
# diagnostic-tracker double-count drifts ~+1 ppb over the 4-day box; the
# pre-fix runaway hit +454 ppb.  5 ppb separates both by ~90x.
GATE = 5.0

# Mechanism-only names the database has no Formula for (N counts from each
# entry's FullName: the organic-nitrate / nitrate-channel family is 1 N, the
# HO2-channel dummies, hydrocarbon lumps and sulfate/sea-salt trackers are 0).
FALLBACK_N = {
    "N": 1, "NO": 1, "NO2": 1, "NO3": 1, "M": 0, "AIR": 0,
    # organic nitrates & nitrate accumulators (FullName says "nitrate")
    "HONIT": 1, "LBRO2N": 1, "LNRO2N": 1, "LTRO2N": 1, "LXRO2N": 1,
    "LISOPNO3": 1, "MONITA": 1, "IONITA": 1, "NIT": 1, "NITs": 1,
    "INDIOL": 1,
    # HO2-channel dummies, hydrocarbon lumps, product lumps, O3 tracers
    "LISOPOH": 0, "LBRO2H": 0, "LNRO2H": 0, "LTRO2H": 0, "LXRO2H": 0,
    "MTPA": 0, "MTPO": 0, "ALK4": 0, "PROD": 0, "O3A": 0, "O3C": 0,
    # sulfate / sea-salt trackers
    "PH2SO4": 0, "PSO4AQ": 0, "SO4s": 0, "SALAAL": 0, "SALACL": 0,
    "SALASO2": 0, "SALASO3": 0, "SALCAL": 0, "SALCCL": 0, "SALCSO2": 0,
    "SALCSO3": 0,
}

FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


def n_count(formula: str) -> int:
    """Nitrogen atoms in a condensed formula (handles CH3C(O)CH3, N2O5, ...)."""
    total = 0
    for elem, num in FORMULA_TOKEN.findall(formula):
        if elem == "N":
            total += int(num) if num else 1
    return total


def load_n_map(db_path: str) -> dict[str, int]:
    """Species name -> N count from the species database (ruamel, because the
    database uses YAML anchors + ``<< : *anchor`` merge keys for core species
    like CH4/O3/NO, and ruamel already resolves them — a hand parser gets
    these wrong).  The upstream file also contains a duplicate key (RNO3),
    hence allow_duplicate_keys."""
    from ruamel.yaml import YAML

    yaml = YAML(typ="safe", pure=True)
    yaml.allow_duplicate_keys = True
    with open(db_path, encoding="utf-8") as f:
        data = yaml.load(f)
    return {name: n_count(str(entry["Formula"]))
            for name, entry in data.items()
            if isinstance(entry, dict) and "Formula" in entry}


def load_box(path: str):
    """(columns-without-t, rows-as-floats) from a box_states CSV."""
    with open(path) as f:
        header = f.readline().rstrip("\n").split(",")
        rows = [[float(v) for v in line.rstrip("\n").split(",")]
                for line in f if line.strip()]
    return header[1:], rows


def n_of(name: str, nmap: dict[str, int]):
    return nmap.get(name, FALLBACK_N.get(name))


def ledger(cols, rows, nmap):
    """Per-row TOTAL N (mol/m^3) over columns resolved by the map; returns
    (totals, unresolved_names, per-species |dN| ranking).  M_eff_<j> carrier
    columns (pre-fix YAMLs) are bath sums, not species — skipped everywhere.
    NaN cells propagate (the caller fails)."""
    unresolved = [c for c in cols
                  if not c.startswith("M_eff_") and n_of(c, nmap) is None]
    j_n = [(i + 1, n_of(c, nmap), c) for i, c in enumerate(cols)
           if n_of(c, nmap) and not c.startswith("M_eff_")]
    totals = [sum(n * row[j] for j, n, _ in j_n) for row in rows]
    ranking = sorted(
        ((abs((rows[-1][j] - rows[0][j]) * n), c)
         for j, n, c in j_n), reverse=True)
    return totals, unresolved, ranking


def audit(path: str, nmap: dict[str, int]):
    """-> (drift ppb-N, HNO3 ppb drift, top contributors, unresolved)."""
    cols, rows = load_box(path)
    totals, unresolved, ranking = ledger(cols, rows, nmap)
    if unresolved:
        return None, None, None, unresolved
    if any(math.isnan(t) for t in totals):
        return math.nan, None, None, []
    drift_ppb = max(abs(t - totals[0]) for t in totals) / C_AIR * 1e9
    hno3 = (rows[-1][cols.index("HNO3") + 1]
            - rows[0][cols.index("HNO3") + 1]) / C_AIR * 1e9
    top = [(d / C_AIR * 1e9, c) for d, c in ranking[:5] if d > 0]
    return drift_ppb, hno3, top, []


def main() -> None:
    if not os.path.exists(DEFAULT_DB):
        sys.exit(f"audit_geoschem_n_ledger: no species database at "
                 f"{DEFAULT_DB}")
    nmap = load_n_map(DEFAULT_DB)

    paths = sys.argv[1:] or [DEFAULT_BOX]
    failures = []
    for path in paths:
        drift, hno3_ppb, top, unresolved = audit(path, nmap)
        if unresolved:
            print(f"FAIL  unresolved species (hard stop — the ledger would "
                  f"silently skip their N): {', '.join(sorted(unresolved))}")
            print(f"      {path}")
            failures.append(path)
            continue
        tag = "PASS" if drift < GATE else "FAIL"
        print(f"{tag}  |total N(t) - N(0)| max = {drift:8.3f} ppb-N  "
              f"(gate {GATE:.0f};  HNO3 t0->end = {hno3_ppb:+8.2f} ppb)")
        if top:
            print("      top |dN| contributors: "
                  + ", ".join(f"{c} {d:+.3f}" for d, c in top))
        print(f"      {path}")
        if drift != drift or drift >= GATE:
            failures.append(path)

    if failures:
        sys.exit(f"audit_geoschem_n_ledger: {len(failures)} file(s) failed")
    print(f"all files within gate {GATE:.0f} ppb-N")


if __name__ == "__main__":
    main()
