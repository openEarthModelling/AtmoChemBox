#!/usr/bin/env python
"""GEOS-Chem fullchem het freeze: the gas-only freeze plus the 62
gc-het-uptake rows and the 6 K_MT gc-het-sulfate-seasalt rows (box-suite
mechanism "geoschem_fullchem_het").

Same conversion path as scripts/geoschem_tuvx_photolysis.py (in-process,
``--engine chemmechsim`` dialect — see that script) but fed the FULL
fullchem.eqn (not the gas-only extract) with the rate-law Fortran
(fullchem_RateLawFuncs.F90), then photolysis-hosted with the same
PHOTOL(N) rewrite onto the 168-channel TUV-x table (byte-identical photo
rows and tables — the mechanism shares the ``_geoschem`` suffix set), then
FILTERED to the heterogeneous families the Julia runtime covers:

  kept    gc-het-uptake (62 rows) + gc-het-sulfate-seasalt (6 K_MT rows)
          — julia/GeosHetRates.jl (GeosHetUptake + GeosKMT)
  dropped gc-het-halide-uptake (41), gc-het-aqueous (6) — no Julia runtime
          yet; their rows would fail load_mechanism (no handler).  Dropped
          at freeze time, not in the converter: the converter stays
          complete, the freeze ships what runs.  (gc-het-n2o5 /
          gc-het-iepox standalone families have zero fullchem.eqn rows —
          their physics lives inside gc-het-uptake terms via the
          hand-authored UPTAKE_TABLE.)

The 68 kept rows lower through the law's own symbolic_rate extension
(direction A step 2): the ars_l1k resistor lives in the RHS over named
default-0 scenario parameters, refreshed on a 60 s grid by the law's layer
(GeosHetRates.geos_het_layer).  The 16 second-order rows are REWRITTEN at
freeze time (option B, 2026-10-31): the educt species (SALACL, HCl, H2O,
SALAAL, …) leaves the equation and becomes a prescribed scenario
concentration (HetScenario.educt_conc) — GEOS-Chem's own box semantics,
where the aerosol/halide reservoir is external to the gas-phase ODE, never
a debited reactant.  The K_MT rows strip BOTH sides (the reactant token
everywhere; the ``- SALAAL/- SALCAL`` alkalinity-return token on the two
SO2+O3 rows — the post-strip row keeps O3 and folds 1/[O3] at the refresh
tick).  Byte-reproducible like the gas freeze (no timestamps, fixed
ordering, repr-precision floats; run twice and md5).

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
# (gc-het-sulfate-seasalt joined the kept set 2026-10-31: GeosKMT.)
DROPPED_CLASSES = ("gc-het-halide-uptake", "gc-het-aqueous")

# Pinned freeze census (mismatch = hard error).  Gas rows are the gas-only
# freeze's counts (965 = 652 arrhenius + 1 three-body + 177 photo + 135
# custom); het adds the 62 uptake rows + the 6 K_MT sulfate-seasalt rows
# (custom total 135+68) — all reference species already in the gas freeze's
# set (the full fullchem.eqn species declarations match the gas-only
# extract's).
EXPECTED = {
    "reactions": 1033,
    "arrhenius": 652,
    "three-body": 1,
    "falloff": 0,
    "wrf-photolysis": 177,
    "custom": 203,
    "custom_breakdown": {
        "gc-arr-mobius": 10, "gc-het-sulfate-seasalt": 6, "gc-het-uptake": 62,
        "gc-ho2ho2": 1, "gc-jpl": 13, "gc-rational-M": 14,
        "gc-troe-branch": 95, "gc-tunneling-plus": 2,
    },
    "species": 357,             # SAME set as the gas freeze
    "negative-A": 16,
    "duplicate": 52,
    "second_order_stripped": 16,   # option-B rewrite: educt left the equation
                                    # (10 uptake + 6 K_MT rows)
}

PROVENANCE = (
    "  geoschem_fullchem_het (box-suite mechanism): geoschem_fullchem_tuvx\n"
    "  plus the 62 gc-het-uptake rows and the 6 gc-het-sulfate-seasalt\n"
    "  K_MT rows.  Source KPP: fullchem.eqn (FULL mechanism, not the\n"
    "  gas-only extract) + fullchem_RateLawFuncs.F90; photolysis hosted on\n"
    "  the same 168-channel TUV-x table (same 177 rows as the gas freeze).\n"
    "  The other 47 heterogeneous rows (41 gc-het-halide-uptake, 6\n"
    "  gc-het-aqueous) are DROPPED at freeze time — no Julia runtime for\n"
    "  them yet.  The 68 kept rows carry per-row het-params (hand-authored\n"
    "  tables: UPTAKE_TABLE in parsers/rate_registry/het_uptake.py,\n"
    "  K_MT_TABLE in het_k_mt.py) and lower through the law's\n"
    "  symbolic_rate extension (ars_l1k resistor in the RHS over named\n"
    "  default-0 scenario parameters, refreshed per step by the law's\n"
    "  layer — julia/GeosHetRates.jl).  Option B (2026-10-31): the 16\n"
    "  second-order rows are rewritten — the educt species left the\n"
    "  equation and is a prescribed HetScenario.educt_conc background\n"
    "  concentration instead (the K_MT rows strip BOTH sides: the\n"
    "  reactant token and the '- SALAAL/- SALCAL' alkalinity-return\n"
    "  product token; the SO2+O3 rows keep O3 in the equation and fold\n"
    "  1/[O3] at the refresh tick).  Generation: python\n"
    "  scripts/geoschem_het_freeze.py (byte-reproducible; same conversion\n"
    "  code path as the gas freeze).\n"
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


def strip_second_order_educts(yaml_text: str, ind: int = 2) -> tuple[str, int]:
    """Option B (2026-10-31): the second-order educt (SALACL, HCl, H2O,
    SALAAL, …) leaves the EQUATION and becomes a prescribed scenario
    concentration (HetScenario.educt_conc in julia/GeosHetRates.jl) —
    GEOS-Chem's own box semantics, where the aerosol/halide reservoir is
    external to the gas-phase ODE, never a debited reactant (a
    kept-but-prescribed educt would drain the tracer below zero from its
    zero X_INIT).  Rewrites every ``second-order`` row: the educt token
    drops from the reactant side, ``order: N`` becomes ``order: N-1``, and
    — the K_MT shape — a ``- educt`` bookkeeping token on the product side
    (the alkalinity the sea salt returns: ``SO2 + SALAAL + O3 => SO4 -
    SALAAL``) drops with it; the ``second-order:`` het-param stays as the
    scenario link.  Gas rows are untouched.  `ind` is the indent of the
    reaction-list ``-`` (2 under a ``reactions:`` key, 0 at top level — the
    julia/geos_het_uptake_fixture.yaml case)."""
    pad, fld = " " * ind, " " * (ind + 2)
    lines = yaml_text.splitlines(keepends=True)
    out: list[str] = []
    block: list[str] = []
    n = 0

    def drop_minus_educt(rhs: str, educt: str) -> str:
        # signed-token split: ["SO4", "-", "SALAAL"]; the first token has an
        # implicit '+' — drop every '- educt' pair (at most one in practice)
        pieces = re.split(r"\s+([+-])\s+", rhs)
        keep = [pieces[0]]
        for i in range(1, len(pieces), 2):
            sign, tok = pieces[i], pieces[i + 1]
            if sign == "-" and tok == educt:
                continue
            if sign == "+" and tok == educt:
                sys.exit(f"geoschem_het_freeze: educt '{educt}' is a real "
                         f"product of '{rhs}' — expected the '- educt' "
                         f"bookkeeping token or nothing")
            keep += [sign, tok]
        return " ".join(keep)

    def flush() -> None:
        nonlocal n
        if not block:
            return
        m = re.search(rf"^{fld}  second-order: (\S+)", "".join(block), re.M)
        if m:
            educt = m.group(1)
            new: list[str] = []
            for ln in block:
                em = re.match(rf"^({pad}- equation: )(.*?)( => )(.*)$",
                              ln.rstrip("\n"))
                if em is not None:
                    lhs, rhs = em.group(2), em.group(4)
                    toks = [t.strip() for t in lhs.split("+")]
                    keep = [t for t in toks if t != educt]
                    if len(keep) != len(toks) - 1:
                        sys.exit(f"geoschem_het_freeze: educt '{educt}' is "
                                 f"not a bare reactant token of '{lhs}'")
                    ln = (f"{em.group(1)}{' + '.join(keep)}{em.group(3)}"
                          f"{drop_minus_educt(rhs, educt)}\n")
                else:
                    om = re.match(rf"^{fld}order: (\d+)\s*$", ln)
                    if om is not None:
                        order = int(om.group(1))
                        if order < 2:
                            sys.exit(f"geoschem_het_freeze: second-order "
                                     f"row with order {order}: {ln!r}")
                        ln = f"{fld}order: {order - 1}\n"
                    elif ln.startswith(f"{pad}- equation:"):
                        sys.exit(f"geoschem_het_freeze: second-order row "
                                 f"with non-irreversible equation: {ln!r}")
                new.append(ln)
            block[:] = new
            n += 1
        out.extend(block)
        block.clear()

    for ln in lines:
        if ln.startswith(f"{pad}- equation:"):
            flush()
        block.append(ln)
    flush()
    return "".join(out), n


def _check(c: dict, dropped: Counter, n_stripped: int) -> None:
    problems = []
    for key, want in EXPECTED.items():
        if want is None or key == "second_order_stripped":
            continue          # checked separately below / not a census key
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
                           "gc-het-aqueous": 6}):
        problems.append(f"dropped families: {dict(dropped)}")
    if n_stripped != EXPECTED["second_order_stripped"]:
        problems.append(f"second-order strips: got {n_stripped}, pinned "
                        f"{EXPECTED['second_order_stripped']}")
    if problems:
        sys.exit("geoschem_het_freeze: census mismatch — " + "; ".join(problems))


def _md5(path: str) -> str:
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def generate() -> None:
    yaml_text = gtp.convert_mech(SOURCE_EQN, SOURCE_F90)
    hosted, tiers = gtp.host_photolysis(yaml_text)
    filtered, dropped = drop_unsupported_het(hosted)
    stripped, n_stripped = strip_second_order_educts(filtered)
    if gtp.DESC_ANCHOR not in stripped:
        sys.exit("geoschem_het_freeze: description anchor lost after filter")
    out = stripped.replace(gtp.DESC_ANCHOR, gtp.DESC_ANCHOR + PROVENANCE)
    with open(OUT_YAML, "w", encoding="utf-8") as f:
        f.write(out)

    c = gtp.census(OUT_YAML)      # same text-scan census as the gas freeze
    _check(c, dropped, n_stripped)
    print(f"wrote {OUT_YAML}")
    print(f"  reactions {c['reactions']} = gas 965 + uptake 62 + K_MT 6 "
          f"(16 second-order educts stripped to scenario); "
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
    stripped, _ = strip_second_order_educts(filtered)
    out = stripped.replace(gtp.DESC_ANCHOR, gtp.DESC_ANCHOR + PROVENANCE)
    again = hashlib.md5(out.encode("utf-8")).hexdigest()
    if again != _md5(OUT_YAML):
        sys.exit("geoschem_het_freeze: regeneration not byte-reproducible")
    print("byte-reproducible: OK")


if __name__ == "__main__":
    main()
