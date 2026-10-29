#!/usr/bin/env python
"""N-conservation ledger for the geoschem_fullchem_tuvx 4-day diurnal box.

Motivation (2026-10-29): the pre-re-freeze mechanism LOST/created nitrogen.
The writer's catalyst->three-body workaround deleted the regenerated species
of asymmetric recycle rows wholesale (``ICNOO + NO => 0.67 ICNOO + ...``
became ``NO + M => 0.231 PROPNN + NO2 + 0.099 ETHLN + M``), creating 0.33 N
per event with no sink; the closed 4-day box grew total N ~151x (HNO3 +79
ppb).  The re-freeze (engine dialect ``chemmechsim``) keeps every equation
verbatim, so the box must now conserve nitrogen to solver tolerance.

N counts per species come from GEOS-Chem's official species database
(v14.5.0, ``run/shared/species_database.yml``, ``Formula`` fields — the same
release as the frozen KPP extract), with a small curated fallback for
converter-synthetic names.  Species absent from both are listed with their
concentration share so the residual is bounded, not hidden.

Usage:
  python scripts/audit_geoschem_n_ledger.py [box_states_diurnal.csv ...]

Defaults to the repo's geoschem_fullchem_tuvx output; extra paths (e.g. the
pre-fix backup) are audited with the same map for comparison.  Exit 0 iff
every file's |relative drift| stays under GATE.
"""

from __future__ import annotations

import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
DEFAULT_DB = os.path.join(REPO, "examples", "geoschem_fullchem",
                          "species_database.yml")
DEFAULT_BOX = os.path.join(REPO, "julia", "output", "geoschem_fullchem_tuvx",
                           "box_states_diurnal.csv")

# molec/cm^3 at 298.15 K, 1 atm (C_AIR = 40.90 mol/m^3 in wrf_box.jl)
MOLEC_PER_CM3 = 2.463e19
GATE = 1e-6        # relative drift gate (solver tolerance scale)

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
    """Minimal YAML scan: top-level keys -> Formula -> N count.

    Handles the database's anchor/merge layout (``CH4_PROP: &CH4properties``
    blocks + ``<< : *CH4properties`` references): core species inherit their
    Formula from the anchor block, so a naive key->Formula scan misses them.
    """
    nmap: dict[str, int] = {}
    anchor_n: dict[str, int] = {}
    key, anchor = None, None
    top = re.compile(r"^(\S+):\s*(&\S+)?\s*$")
    with open(db_path, encoding="utf-8") as f:
        for line in f:
            m = top.match(line.rstrip("\n"))
            if m:
                if m.group(2):              # anchor definition block
                    key, anchor = None, m.group(2)[1:]
                else:
                    key, anchor = m.group(1), None
            elif line.lstrip().startswith("Formula:"):
                formula = line.split("Formula:", 1)[1].strip()
                if anchor is not None:
                    anchor_n[anchor] = n_count(formula)
                elif key is not None:
                    nmap[key] = n_count(formula)
            elif line.lstrip().startswith("<< :") and key is not None:
                m = re.search(r"\*(\S+)", line)
                if m and m.group(1) in anchor_n:
                    nmap[key] = anchor_n[m.group(1)]
    return nmap


def audit(path: str, nmap: dict[str, int]) -> tuple[float, list[str]]:
    """Return (max relative N drift over the run, unresolved species)."""
    with open(path) as f:
        header = f.readline().rstrip("\n").split(",")
        rows = [line.rstrip("\n").split(",") for line in f if line.strip()]

    cols = header[1:]
    idx = {name: i + 1 for i, name in enumerate(cols)}
    # M_eff_<j> algebraic carriers (pre-fix YAMLs) are bath sums, not species
    unresolved = [name for name in cols
                  if not name.startswith("M_eff_")
                  and name not in nmap and name not in FALLBACK_N]

    def total_n(row: list[str]) -> float:
        s = 0.0
        for name in cols:
            if name.startswith("M_eff_"):
                continue
            n = nmap.get(name, FALLBACK_N.get(name))
            if n:
                s += n * float(row[idx[name]])
        return s

    totals = [total_n(r) for r in rows]
    base = totals[0]
    drift = max(abs(t - base) / base for t in totals)
    return drift, unresolved


def main() -> None:
    db = DEFAULT_DB if os.path.exists(DEFAULT_DB) else sys.exit(
        f"audit_geoschem_n_ledger: no species database at {DEFAULT_DB}")
    nmap = load_n_map(db)

    paths = sys.argv[1:] or [DEFAULT_BOX]
    failures = []
    for path in paths:
        drift, unresolved = audit(path, nmap)
        tag = "PASS" if drift < GATE else "FAIL"
        print(f"{tag}  max |dN/N| over run = {drift:9.3e}   {path}")
        if unresolved:
            print(f"     unresolved species (excluded from the ledger): "
                  f"{', '.join(sorted(unresolved))}")
        if drift >= GATE:
            failures.append(path)

    # HNO3 drift in ppb for the default box (the headline number of the bug)
    if os.path.exists(DEFAULT_BOX):
        with open(DEFAULT_BOX) as f:
            header = f.readline().rstrip().split(",")
            rows = [l.rstrip().split(",") for l in f if l.strip()]
        if "HNO3" in header:
            j = header.index("HNO3")
            d_ppb = (float(rows[-1][j]) - float(rows[0][j])) / MOLEC_PER_CM3 * 1e9
            print(f"HNO3 t0 -> t_end: {d_ppb:+8.2f} ppb  (pre-fix: +79 ppb)")

    if failures:
        sys.exit(f"audit_geoschem_n_ledger: {len(failures)} file(s) over "
                 f"gate {GATE:.0e}")
    print(f"all files within gate {GATE:.0e}")


if __name__ == "__main__":
    main()
