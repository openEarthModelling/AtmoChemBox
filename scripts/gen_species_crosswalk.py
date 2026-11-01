#!/usr/bin/env python
"""Generate julia_runner/data/species_crosswalk.csv — concept-keyed species resolution.

Mechanism species names are NEVER renamed across the 30 WRF conversions
(Batch8 decision D); the crosswalk is the single analysis-side table mapping
cross-mechanism CONCEPTS (O3, OH, formaldehyde, the isoprene parent, ...) to
each mechanism's actual species name. The box driver and the figure scripts
read it instead of hardcoding alias lists.

Concept resolution: case-insensitive exact match, first candidate wins
(candidates ordered most-canonical first). The isoprene PARENT is resolved
per family: RACM/RADM2 name the parent ISO (their ISOP is the peroxy adduct —
parent and adduct must not be conflated), CRI uses C5H8, SAPRC ISOPRENE.
A concept a mechanism genuinely lacks gets no row.

Run after regenerating mechanisms/<family>/*.yaml (stale rows are the failure
mode the box driver's startup check catches):

  python3 scripts/gen_species_crosswalk.py
"""

import csv
import os
import sys

import ruamel.yaml

HERE = os.path.dirname(os.path.abspath(__file__))
MECH_DIR = os.path.join(HERE, "..", "mechanisms")
OUT = os.path.join(HERE, "..", "julia_runner", "data", "species_crosswalk.csv")

# ordered candidate names per concept; first present in the mechanism wins
CONCEPTS = [
    ("O3",    ["O3"]),
    ("NO",    ["NO"]),
    ("NO2",   ["NO2"]),
    ("OH",    ["OH", "HO"]),
    ("HO2",   ["HO2"]),
    ("H2O2",  ["H2O2"]),
    ("HCHO",  ["HCHO", "CH2O", "FORM"]),   # mozart CH2O, cb05 form
    ("PAN",   ["PAN", "PNA"]),             # cbm4's peroxyacyl nitrate is PNA
    ("CO",    ["CO"]),
    ("CH4",   ["CH4"]),
    ("HNO3",  ["HNO3"]),
    ("HONO",  ["HONO", "HNO2"]),
    ("NO3",   ["NO3"]),
    ("SO2",   ["SO2"]),
    ("NH3",   ["NH3"]),
    ("HCOOH", ["HCOOH", "ORA1"]),          # RACM formic acid
    ("CH3OH", ["CH3OH", "MEOH", "MOH"]),   # GEOS-Chem fullchem methanol is MOH
    ("C2H6",  ["C2H6"]),
    ("DMS",   ["DMS"]),
]

# isoprene PARENT: family-specific first candidate, then the generic ladder
ISOP_FAMILIES = [
    (("radm2", "radm2sorg", "racm", "racm_mim", "racmpm", "racmsorg",
      "racmsorg_aqchem", "racm_esrlsorg", "racm_esrlsorg_aqchem",
      "racm_soa_vbs", "racm_soa_vbs_aqchem", "racm_soa_vbs_het", "gocartracm"),
     ["ISO"]),
    (("crimech", "cri_mosaic_4bin_aq", "cri_mosaic_8bin_aq"), ["C5H8"]),
]
ISOP_LADDER = ["ISOP", "ISOPRENE", "C5H8", "ISO"]

# MCM v3.3.1 isoprene, TUV-x-hosted (scripts/mcm_tuvx_photolysis.py output; NOT a
# WRF conversion): pinned 15-concept subset instead of the generic ladder, which
# would also resolve NO3/SO2/C2H6 the analysis side does not compare on. Rows are
# validated against the YAML species list below — a missing name aborts loudly.
MCM_TUVX = "mcm_isoprene_tuvx"
MCM_TUVX_ROWS = [
    ("ISOP_PARENT", "C5H8"),
    ("O3", "O3"), ("NO", "NO"), ("NO2", "NO2"), ("OH", "OH"), ("HO2", "HO2"),
    ("H2O2", "H2O2"), ("HCHO", "HCHO"), ("PAN", "PAN"), ("CO", "CO"),
    ("CH4", "CH4"), ("HNO3", "HNO3"), ("HONO", "HONO"),
    ("HCOOH", "HCOOH"), ("CH3OH", "CH3OH"),
]

# GEOS-Chem v14.5 fullchem gas-only extract, TUV-x-hosted
# (scripts/geoschem_tuvx_photolysis.py output; NOT a WRF conversion): pinned
# subset like MCM's. GEOS-Chem naming: formaldehyde CH2O, HONO HNO2, methanol
# MOH. The gas-only extract has no NH3 (concept stays blank); its photolysis
# runs on the 168-channel geoschem table, not the shared 42-channel one.
GC_TUVX = "geoschem_fullchem_tuvx"
# row order mirrors CONCEPTS so a regeneration is byte-identical to what the
# generic ladder already emitted when the mechanism YAML landed
GC_TUVX_ROWS = [
    ("ISOP_PARENT", "ISOP"),
    ("O3", "O3"), ("NO", "NO"), ("NO2", "NO2"), ("OH", "OH"), ("HO2", "HO2"),
    ("H2O2", "H2O2"), ("HCHO", "CH2O"), ("PAN", "PAN"), ("CO", "CO"),
    ("CH4", "CH4"), ("HNO3", "HNO3"), ("HONO", "HNO2"), ("NO3", "NO3"),
    ("SO2", "SO2"), ("HCOOH", "HCOOH"), ("CH3OH", "MOH"),
    ("C2H6", "C2H6"), ("DMS", "DMS"),
]


def isop_candidates(mech):
    for members, first in ISOP_FAMILIES:
        if mech in members:
            return first + [c for c in ISOP_LADDER if c not in first]
    return ISOP_LADDER


def main():
    yaml = ruamel.yaml.YAML(typ="safe")
    # family layout: mechanisms/<family>/<mech>.yaml (stems unique repo-wide)
    yaml_paths = sorted(
        os.path.join(_d, f)
        for _d in os.listdir(MECH_DIR) if os.path.isdir(os.path.join(MECH_DIR, _d))
        for f in os.listdir(os.path.join(MECH_DIR, _d)) if f.endswith(".yaml"))
    mechs = [os.path.splitext(os.path.basename(p))[0] for p in yaml_paths]
    if not mechs:
        sys.exit(f"no mechanisms under {MECH_DIR}")
    rows = []
    for mech, rel in zip(mechs, yaml_paths):
        with open(os.path.join(MECH_DIR, rel)) as f:
            names = {n.upper(): n for n in yaml.load(f)["phases"][0]["species"]}
        pinned = {MCM_TUVX: "MCM_TUVX_ROWS", GC_TUVX: "GC_TUVX_ROWS"}.get(mech)
        if pinned:
            pinned_rows = MCM_TUVX_ROWS if mech == MCM_TUVX else GC_TUVX_ROWS
            for concept, species in pinned_rows:
                if species.upper() not in names:
                    sys.exit(f"{mech} lacks pinned crosswalk species '{species}' "
                             f"({concept}) — mechanism drifted; update {pinned}")
                rows.append((concept, mech, names[species.upper()]))
            continue
        concepts = [("ISOP_PARENT", isop_candidates(mech))] + CONCEPTS
        for concept, candidates in concepts:
            hit = next((names[c.upper()] for c in candidates if c.upper() in names), None)
            if hit is not None:
                rows.append((concept, mech, hit))
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["concept", "mech", "species"])
        w.writerows(rows)
    n_isop = sum(1 for r in rows if r[0] == "ISOP_PARENT")
    print(f"{OUT}: {len(rows)} rows, {len(mechs)} mechanisms, "
          f"isop parent resolved for {n_isop}/{len(mechs)}")


if __name__ == "__main__":
    main()
