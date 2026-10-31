#!/usr/bin/env python
"""GEOS-Chem fullchem het-uptake freeze: the gas-only freeze plus the 62
gc-het-uptake rows (box-suite mechanism "geoschem_fullchem_het").

Same conversion path as scripts/geoschem_tuvx_photolysis.py (in-process,
``--engine chemmechsim`` dialect — see that script) but fed the FULL
fullchem.eqn (not the gas-only extract) with the rate-law Fortran
(fullchem_RateLawFuncs.F90), then photolysis-hosted with the same
PHOTOL(N) rewrite onto the 168-channel TUV-x table (byte-identical photo
rows and tables — the mechanism shares the ``_geoschem`` suffix set), then
FILTERED to the heterogeneous families the Julia runtime covers:

  kept    gc-het-uptake (62 rows) — julia/GeosHetRates.jl
  dropped gc-het-halide-uptake (41), gc-het-sulfate-seasalt (6),
          gc-het-aqueous (6) — no Julia runtime yet; their rows would fail
          load_mechanism (no handler).  Dropped at freeze time, not in the
          converter: the converter stays complete, the freeze ships what
          runs.  (gc-het-n2o5 / gc-het-iepox standalone families have zero
          fullchem.eqn rows — their physics lives inside gc-het-uptake
          terms via the hand-authored UPTAKE_TABLE.)

The 62 kept rows materialize as default-0 ``k_{j}_A`` parameters — the box
driver (BoxCore het layer + julia/het_box.jl) writes their values per step
from a HetScenario (Gap 2).  Byte-reproducible like the gas freeze (no
timestamps, fixed ordering, repr-precision floats; run twice and md5).

Outputs:
  julia/mechanisms/geoschem_fullchem_het.yaml     hosted+filtered mechanism

Never touches the gas-only freeze or the TUV-x tables.
"""

from __future__ import annotations

import hashlib
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
sys.path.insert(0, REPO)      # kpp_cantera_converter package
sys.path.insert(0, HERE)      # geoschem_tuvx_photolysis

import geoschem_tuvx_photolysis as gtp          # noqa: E402

SOURCE_EQN = os.path.join(REPO, "examples", "geoschem_fullchem", "fullchem.eqn")
SOURCE_F90 = os.path.join(
    REPO, "examples", "geoschem_fullchem", "fullchem_RateLawFuncs.F90"
)
OUT_YAML = os.path.join(REPO, "julia", "mechanisms", "geoschem_fullchem_het.yaml")

# Heterogeneous families WITHOUT a Julia runtime — dropped at freeze time.
DROPPED_CLASSES = ("gc-het-halide-uptake", "gc-het-sulfate-seasalt",
                   "gc-het-aqueous")

# Pinned freeze census (mismatch = hard error).  Gas rows are the gas-only
# freeze's counts (965 = 652 arrhenius + 1 three-body + 177 photo + 135
# custom); het adds the 62 uptake rows (custom total 135+62) and the
# het-only species the uptake equations reference (educts/products not in
# the gas-only extract).
EXPECTED = {
    "reactions": 1027,
    "arrhenius": 652,
    "three-body": 1,
    "falloff": 0,
    "wrf-photolysis": 177,
    "custom": 197,
    "custom_breakdown": {
        "gc-arr-mobius": 10, "gc-het-uptake": 62, "gc-ho2ho2": 1,
        "gc-jpl": 13, "gc-rational-M": 14, "gc-troe-branch": 95,
        "gc-tunneling-plus": 2,
    },
    "species": 357,             # SAME set as the gas freeze — the 62 uptake
                                # rows reference only gas-set species
    "negative-A": 16,
    "duplicate": 52,
}

PROVENANCE = (
    "  geoschem_fullchem_het (box-suite mechanism): geoschem_fullchem_tuvx\n"
    "  plus the 62 gc-het-uptake rows.  Source KPP: fullchem.eqn (FULL\n"
    "  mechanism, not the gas-only extract) + fullchem_RateLawFuncs.F90;\n"
    "  photolysis hosted on the same 168-channel TUV-x table (same 177\n"
    "  rows as the gas freeze).  The other 53 heterogeneous rows (41\n"
    "  gc-het-halide-uptake, 6 gc-het-sulfate-seasalt, 6 gc-het-aqueous)\n"
    "  are DROPPED at freeze time — no Julia runtime for them yet.\n"
    "  The 62 kept rows carry per-row het-params (hand-authored\n"
    "  UPTAKE_TABLE, parsers/rate_registry/het_uptake.py) and materialize\n"
    "  as default-0 k_{j}_A parameters: the box driver (julia/het_box.jl\n"
    "  via the BoxCore het layer) computes them per step from a HetScenario\n"
    "  (julia/GeosHetRates.jl).  Generation: python scripts/geoschem_het_freeze.py\n"
    "  (byte-reproducible; same conversion code path as the gas freeze).\n"
)


def drop_unsupported_het(yaml_text: str) -> tuple[str, Counter]:
    """Remove the heterogeneous row blocks whose families have no Julia
    runtime.  Reaction rows are blocks starting ``  - equation:``; the
    family sits on the block's ``type:`` line."""
    lines = yaml_text.splitlines(keepends=True)
    out: list[str] = []
    dropped: Counter = Counter()
    block: list[str] = []          # current reaction block (starts at '- equation:')

    def flush() -> None:
        if not block:
            return
        m = re.search(r"^    type: ([\w-]+)", "".join(block), re.M)
        cls = m.group(1) if m else None
        if cls in DROPPED_CLASSES:
            dropped[cls] += 1
        else:
            out.extend(block)
        block.clear()

    for ln in lines:
        if ln.startswith("  - equation:"):
            flush()
        block.append(ln)
        # description/species/phases sections precede reactions; only buffer
        # once inside the reactions section (first '- equation:' seen)
    flush()
    return "".join(out), dropped


def _check(c: dict, dropped: Counter) -> None:
    problems = []
    for key, want in EXPECTED.items():
        if want is None:
            continue
        if key == "custom_breakdown":
            if c["custom_breakdown"] != want:
                problems.append(f"custom breakdown: got {c['custom_breakdown']}")
        elif c[key] != want:
            problems.append(f"{key}: got {c[key]}, pinned {want}")
    total = (c["arrhenius"] + c["three-body"] + c["falloff"]
             + c["wrf-photolysis"] + c["custom"])
    if total != c["reactions"]:
        problems.append(f"type sum {total} != reaction count {c['reactions']}")
    if dropped != Counter({"gc-het-halide-uptake": 41,
                           "gc-het-sulfate-seasalt": 6,
                           "gc-het-aqueous": 6}):
        problems.append(f"dropped families: {dict(dropped)}")
    if problems:
        sys.exit("geoschem_het_freeze: census mismatch — " + "; ".join(problems))


def _md5(path: str) -> str:
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def generate() -> None:
    yaml_text = gtp.convert_mech(SOURCE_EQN, SOURCE_F90)
    hosted, tiers = gtp.host_photolysis(yaml_text)
    filtered, dropped = drop_unsupported_het(hosted)
    if gtp.DESC_ANCHOR not in filtered:
        sys.exit("geoschem_het_freeze: description anchor lost after filter")
    out = filtered.replace(gtp.DESC_ANCHOR, gtp.DESC_ANCHOR + PROVENANCE)
    with open(OUT_YAML, "w", encoding="utf-8") as f:
        f.write(out)

    c = gtp.census(OUT_YAML)      # same text-scan census as the gas freeze
    _check(c, dropped)
    print(f"wrote {OUT_YAML}")
    print(f"  reactions {c['reactions']} = gas 965 + uptake 62; "
          f"species {c['species']}; duplicate {c['duplicate']}; "
          f"negative-A {c['negative-A']}")
    print(f"  photo tiers {dict(tiers)}; dropped {dict(dropped)}")
    print(f"  md5 {_md5(OUT_YAML)}")


def main() -> None:
    generate()
    # byte-reproducibility gate: regenerate in-memory and md5-compare
    yaml_text = gtp.convert_mech(SOURCE_EQN, SOURCE_F90)
    hosted, _ = gtp.host_photolysis(yaml_text)
    filtered, _ = drop_unsupported_het(hosted)
    out = filtered.replace(gtp.DESC_ANCHOR, gtp.DESC_ANCHOR + PROVENANCE)
    again = hashlib.md5(out.encode("utf-8")).hexdigest()
    if again != _md5(OUT_YAML):
        sys.exit("geoschem_het_freeze: regeneration not byte-reproducible")
    print("byte-reproducible: OK")


if __name__ == "__main__":
    main()
