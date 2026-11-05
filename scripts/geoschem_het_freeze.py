#!/usr/bin/env python
"""GEOS-Chem fullchem het freeze: the gas-only freeze plus the 62
gc-het-uptake rows, the 6 K_MT gc-het-sulfate-seasalt rows, the 41
gc-het-halide-uptake rows and the 6 gc-het-aqueous K_CLD rows (box-suite
mechanism "geoschem_fullchem_het").

Same conversion path as scripts/geoschem_tuvx_photolysis.py (in-process,
``--engine chemmechsim`` dialect — see that script) but fed the FULL
fullchem.eqn (not the gas-only extract) with the rate-law Fortran
(fullchem_RateLawFuncs.F90), then photolysis-hosted with the same
PHOTOL(N) rewrite onto the 168-channel TUV-x table (byte-identical photo
rows and tables — the mechanism shares the ``_geoschem`` suffix set), then
FILTERED to the heterogeneous families the Julia runtime covers:

  kept    gc-het-uptake (62 rows) + gc-het-sulfate-seasalt (6 K_MT rows)
          + gc-het-halide-uptake (41 rows) + gc-het-aqueous (6 K_CLD rows,
          P3 2026-10-31) — julia_runner/src/GEOS_Chem/GEOS_Chem_Het.jl
          (GEOS_Chem_HetUptake + GEOS_Chem_KMT
          + GEOS_Chem_KCld; the halide rows reuse GEOS_Chem_HetUptake via the
          state-second-order/tail extensions)
  dropped none — every heterogeneous family with fullchem.eqn rows now
          has a Julia runtime.  (gc-het-n2o5 / gc-het-iepox standalone
          families have zero fullchem.eqn rows — their physics lives
          inside gc-het-uptake terms via the hand-authored UPTAKE_TABLE.
          DROPPED_CLASSES stays as the mechanism for any future family.)

The 115 kept rows lower through the law's own symbolic_rate extension
(direction A step 2): the ars_l1k resistor lives in the RHS over named
default-0 scenario parameters, refreshed on a 60 s grid by the law's layer
(GEOS_Chem_Het.geos_chem_het_layer).  The second-order rows are REWRITTEN at
freeze time (option B, 2026-10-31): the educt species leaves the equation
and becomes a prescribed scenario concentration (HetScenario.educt_conc)
— GEOS-Chem's own box semantics, where the aerosol/halide reservoir is
external to the gas-phase ODE, never a debited reactant.  That rewrite
applies to the AEROSOL-educt rows only (``second-order``: 42 rows = the
16 uptake/K_MT educts SALACL/SALCCL/HCl/HBr/H2O/SALAAL/SALCAL plus the 26
halide educts BrSALA/BrSALC/SALACL/SALCCL — the Ibrkdn family's 12 rows
among them).  The 15 halide GAS-educt rows (H2O/HCl/HBr/SO2 —
``state-second-order``:) KEEP their educt as a state reactant (order 2):
a gas species is a real tracer, not a reservoir; the row lowers as
``k_{j}_K2 · c_gas · c_educt`` with k_K2 refreshed per tick.  The K_MT
rows strip BOTH sides (the reactant token everywhere; the
``- SALAAL/- SALCAL`` alkalinity-return token on the two SO2+O3 rows —
the post-strip row keeps O3 and folds 1/[O3] at the refresh tick).
Byte-reproducible like the gas freeze (no timestamps, fixed ordering,
repr-precision floats; run twice and md5).

Outputs:
  mechanisms/geoschem_fullchem_het.yaml           hosted+filtered mechanism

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

SOURCE_EQN = os.path.join(
    REPO, "origin_mechanisms", "geoschem_14.5.0", "fullchem.eqn"
)
SOURCE_F90 = os.path.join(
    REPO, "origin_mechanisms", "geoschem_14.5.0", "fullchem_RateLawFuncs.F90"
)
OUT_YAML = os.path.join(
    REPO, "mechanisms", "geoschem_14.5.0", "geoschem_fullchem_het.yaml"
)

# Heterogeneous families WITHOUT a Julia runtime — dropped at freeze time.
# (gc-het-sulfate-seasalt joined the kept set 2026-10-31: GEOS_Chem_KMT;
#  gc-het-halide-uptake joined 2026-10-31: the GEOS_Chem_HetUptake P2 extensions;
#  gc-het-aqueous joined 2026-10-31: GEOS_Chem_KCld, P3 — the list is now empty.)
DROPPED_CLASSES = ()


def _expected_het_1450():
    """Pinned freeze census (mismatch = hard error).  Gas rows are the gas-only
    freeze's counts (965 = 652 arrhenius + 1 three-body + 177 photo + 135
    custom); het adds the 62 uptake rows + the 6 K_MT sulfate-seasalt rows +
    the 41 halide rows + the 6 K_CLD aqueous rows (custom total 135+115) —
    all reference species already in the gas freeze's set (the full
    fullchem.eqn species declarations match the gas-only extract's)."""
    return {
        "reactions": 1080,
        "arrhenius": 652,
        "three-body": 1,
        "falloff": 0,
        "wrf-photolysis": 177,
        "custom": 250,
        "custom_breakdown": {
            "gc-arr-mobius": 10, "gc-het-aqueous": 6,
            "gc-het-halide-uptake": 41,
            "gc-het-sulfate-seasalt": 6, "gc-het-uptake": 62,
            "gc-ho2ho2": 1, "gc-jpl": 13, "gc-rational-M": 14,
            "gc-troe-branch": 95, "gc-tunneling-plus": 2,
        },
        "species": 357,             # SAME set as the gas freeze
        "negative-A": 16,
        "duplicate": 94,            # gas 52 + SO2 dual channels x4 + 36 strip
                                    # collisions (educt-only differences: the
                                    # SSA/SSC rows of one gas species collapse
                                    # to the same post-strip equation) + the
                                    # K_MT(1)/K_CLD(2) pair — the alkaline
                                    # sea-salt and in-cloud O3 channels of
                                    # S(IV) oxidation share SO2 + O3 => SO4
        "second_order_stripped": 42,   # option-B rewrite: educt left the equation
                                        # (10 uptake + 6 K_MT + 26 halide rows)
        "state_second_order": 15,      # halide gas-educt rows (educt kept)
    }


def _expected_het_1480():
    """14.8.0 het freeze: the gas side gains the MDL+OH arrhenius row
    (965->966), het gains 8 rows — 5 SO2uptkby* uptake (62->67), 2
    gc-het-so2-mp (HMSDecomp/HMSOxidation), 1 gc-het-cloud-mdl (K_MDL) —
    and the species set grows by the 6 multiphase diagnostics (363).
    Strips stay 42 (the new order-2 rows are state-second-order —
    option B strips aerosol educts only); state-second-order 15->19 (the
    4 kIIR1Ltd-limited SO2uptkby rows keep their oxidant educt as a gas
    tracer).  duplicate 94->92: the K_MT(1)/K_CLD(2) collision pair is
    GONE — the K_CLD rows gained PSO4AQ/PHMSAQ/LHMSAQ diagnostic products
    in 14.8.0, so `SO2 + O3 => SO4 + PSO4AQ` no longer matches the
    post-strip `SO2 + O3 => SO4`."""
    return {
        "reactions": 1089,
        "arrhenius": 653,
        "three-body": 1,
        "falloff": 0,
        "wrf-photolysis": 177,
        "custom": 258,
        "custom_breakdown": {
            "gc-arr-mobius": 10, "gc-het-aqueous": 6,
            "gc-het-cloud-mdl": 1, "gc-het-halide-uptake": 41,
            "gc-het-so2-mp": 2, "gc-het-sulfate-seasalt": 6,
            "gc-het-uptake": 67,
            "gc-ho2ho2": 1, "gc-jpl": 13, "gc-rational-M": 14,
            "gc-troe-branch": 95, "gc-tunneling-plus": 2,
        },
        "species": 363,             # SAME set as the 14.8.0 gas freeze
        "negative-A": 16,
        "duplicate": 92,
        "second_order_stripped": 42,
        "state_second_order": 19,
    }


def _expected_het_1480_unstripped():
    """Fix ④ (2026-11-04, docs/het_parity_closeout_design.md §6) — the
    KEEPER variant of the 14.8.0 het freeze: same conversion pipeline,
    but the 42 option-B strip rows keep their educt as a STATE reactant
    (the P2 gas-educt-keeper shape): equation and `order:` untouched
    (the converter's own pre-strip emission — the K_MT SO2+O3 rows carry
    their original `SO2 + SALAAL + O3 => SO4 - SALAAL` equations at
    order 3), the het-params key renamed ``second-order:`` ->
    ``state-second-order:``.  Rows/species/types identical to the
    shipped freeze (1089/363); state-second-order 19 + 42 = 61, strips
    0.  duplicate 92 -> 56: the 36 strip-collision flags are gone (each
    keeper equation keeps its distinguishing educt, so nothing NEW
    collides — flag_strip_collisions adds 0 in keeper mode)."""
    d = _expected_het_1480()
    d["duplicate"] = 56
    d["second_order_stripped"] = 0
    d["state_second_order"] = 61
    return d


_PROVENANCE_HEAD = (
    "  {stem} (box-suite mechanism): {gas_stem}\n"
    "  plus the {uptake} gc-het-uptake rows, the 6 gc-het-sulfate-seasalt K_MT\n"
    "  rows, the 41 gc-het-halide-uptake rows and the 6 gc-het-aqueous\n"
    "  K_CLD rows{extra}.  Source KPP:\n"
    "  fullchem.eqn (FULL mechanism, not the gas-only extract) +\n"
    "  fullchem_RateLawFuncs.F90; photolysis hosted on the same\n"
    "  168-channel TUV-x table (same 177 rows as the gas freeze).  Every\n"
    "  heterogeneous family with fullchem.eqn rows ships (no drops,\n"
    "  2026-10-31 P3).  The {kept} kept rows carry\n"
    "  per-row het-params (hand-authored tables: UPTAKE_TABLE in\n"
    "  parsers/rate_registry/het_uptake.py, K_MT_TABLE in het_k_mt.py,\n"
    "  HALIDE_TABLE in het_halide.py; the K_CLD rows carry index only —\n"
    "  the family's physics is literals in the GeosKCld kernel) and lower\n"
    "  through the law's\n"
    "  symbolic_rate extension (ars_l1k resistor in the RHS over named\n"
    "  default-0 scenario parameters, refreshed per step by the law's\n"
    "  layer — julia_runner/src/GEOS_Chem/GEOS_Chem_Het.jl).  Option B (2026-10-31): the 42\n"
    "  aerosol-educt second-order rows are rewritten — the educt species\n"
    "  left the equation and is a prescribed HetScenario.educt_conc\n"
    "  background concentration instead (the K_MT rows strip BOTH sides:\n"
    "  the reactant token and the '- SALAAL/- SALCAL' alkalinity-return\n"
    "  product token; the SO2+O3 rows keep O3 in the equation and fold\n"
    "  1/[O3] at the refresh tick).  The {nstate} halide GAS-educt rows\n"
    "  (state-second-order: H2O/HCl/HBr/SO2{state_extra}) keep their educt as a state\n"
    "  reactant — a gas species is a real tracer, not a reservoir.\n"
    "  Generation: python scripts/geoschem_het_freeze.py{gen}\n"
    "  (byte-reproducible; same conversion code path as the gas freeze).\n"
)

FAMILIES = {
    "geoschem_14.5.0": {
        "source_eqn": SOURCE_EQN,
        "source_f90": SOURCE_F90,
        "out_yaml": OUT_YAML,
        "expected": _expected_het_1450,
        "provenance": _PROVENANCE_HEAD.format(
            stem="geoschem_fullchem_het", gas_stem="geoschem_fullchem_tuvx",
            uptake=62, extra="", kept=115, nstate=15, state_extra="", gen="",
        ),
    },
    "geoschem_14.8.0": {
        "source_eqn": os.path.join(
            REPO, "origin_mechanisms", "geoschem_14.8.0", "fullchem",
            "fullchem.eqn",
        ),
        "source_f90": os.path.join(
            REPO, "origin_mechanisms", "geoschem_14.8.0", "fullchem",
            "fullchem_RateLawFuncs.F90",
        ),
        "out_yaml": os.path.join(
            REPO, "mechanisms", "geoschem_14.8.0",
            "geoschem_fullchem_het_1480.yaml",
        ),
        "expected": _expected_het_1480,
        "provenance": _PROVENANCE_HEAD.format(
            stem="geoschem_fullchem_het_1480",
            gas_stem="geoschem_fullchem_tuvx_1480",
            uptake=67,
            extra=" and the 14.8.0 additions (the 5 SO2uptkby* rows, the 2\n"
                  "  gc-het-so2-mp HMS rows, the 1 gc-het-cloud-mdl K_MDL row)",
            kept=123, nstate=19,
            state_extra="; the 14.8.0 SO2uptkby rows' oxidant educts",
            gen=" --family geoschem_14.8.0",
        ),
    },
}

# Fix ④ (2026-11-04, docs/het_parity_closeout_design.md §6): the KEEPER
# variant of the 14.8.0 freeze — a NEW sibling YAML, never a rewrite of the
# shipped one.  Same pipeline/output counts; the 42 option-B rows keep
# their educt as a STATE reactant (KPP's own mechanism shape: the aerosol/
# halide reservoirs evolve natively inside the integrator instead of being
# prescribed HetScenario.educt_conc backgrounds).
VARIANT_OUT_YAML = os.path.join(
    REPO, "mechanisms", "geoschem_14.8.0",
    "geoschem_fullchem_het_1480_unstripped.yaml",
)
VARIANT_PROVENANCE = _PROVENANCE_HEAD.format(
    stem="geoschem_fullchem_het_1480_unstripped",
    gas_stem="geoschem_fullchem_tuvx_1480",
    uptake=67,
    extra=" and the 14.8.0 additions (the 5 SO2uptkby* rows, the 2\n"
          "  gc-het-so2-mp HMS rows, the 1 gc-het-cloud-mdl K_MDL row)",
    kept=123, nstate=61,
    state_extra="; the 14.8.0 SO2uptkby rows' oxidant educts; the 42\n"
                "  fix-iv keeper rows (educts in-equation)",
    gen=" --family geoschem_14.8.0 --keep-educts",
) + (
    "  Fix ④ KEEPER VARIANT (--keep-educts, 2026-11-04): the 42\n"
    "  option-B strip rows keep their educt as a STATE reactant in the\n"
    "  equation (order 2; the K_MT(1)/(4) SO2+O3 rows order 3 with the\n"
    "  original `- SALAAL/- SALCAL` alkalinity-return product tokens —\n"
    "  the Julia ODE nets them to nu=2 educt consumption automatically);\n"
    "  the reservoirs deplete natively inside the integrator (KPP parity)\n"
    "  instead of through prescribed educt_conc backgrounds.  The\n"
    "  negative product tokens are a Julia/ChemMechSim-only dialect —\n"
    "  Cantera itself cannot load this variant.\n"
)

# Active family (set_family rebinds the module globals).
FAMILY = "geoschem_14.5.0"
EXPECTED = _expected_het_1450()
PROVENANCE = FAMILIES[FAMILY]["provenance"]


def set_family(name: str) -> None:
    global FAMILY, SOURCE_EQN, SOURCE_F90, OUT_YAML, EXPECTED, PROVENANCE
    if name not in FAMILIES:
        sys.exit(f"geoschem_het_freeze: unknown family {name!r} "
                 f"(have {sorted(FAMILIES)})")
    FAMILY = name
    SOURCE_EQN = FAMILIES[name]["source_eqn"]
    SOURCE_F90 = FAMILIES[name]["source_f90"]
    OUT_YAML = FAMILIES[name]["out_yaml"]
    EXPECTED = FAMILIES[name]["expected"]()
    PROVENANCE = FAMILIES[name]["provenance"]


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


def strip_second_order_educts(yaml_text: str, ind: int = 2) -> tuple[str, int, int]:
    """Option B (2026-10-31): the second-order educt (SALACL, HCl, H2O,
    SALAAL, …) leaves the EQUATION and becomes a prescribed scenario
    concentration (HetScenario.educt_conc in julia_runner/src/GEOS_Chem/state/common.jl,
    module GEOS_Chem_State hosted by GEOS_Chem_Het.jl) —
    GEOS-Chem's own box semantics, where the aerosol/halide reservoir is
    external to the gas-phase ODE, never a debited reactant (a
    kept-but-prescribed educt would drain the tracer below zero from its
    zero X_INIT).  Rewrites every ``second-order`` row: the educt token
    drops from the reactant side, ``order: N`` becomes ``order: N-1``, and
    — the K_MT shape — a ``- educt`` bookkeeping token on the product side
    (the alkalinity the sea salt returns: ``SO2 + SALAAL + O3 => SO4 -
    SALAAL``) drops with it; the ``second-order:`` het-param stays as the
    scenario link.  The halide GAS-educt rows (``state-second-order:`` —
    H2O/HCl/HBr/SO2) are NOT stripped: the educt stays a state reactant
    (order 2), a real tracer rather than a reservoir — the ``^...second-
    order:`` match below cannot hit the ``state-second-order:`` line, and
    the returned state count pins that.  Gas rows are untouched.  `ind` is
    the indent of the reaction-list ``-`` (2 under a ``reactions:`` key, 0
    at top level — the julia_runner/fixtures/geos_het_uptake_fixture.yaml case)."""
    pad, fld = " " * ind, " " * (ind + 2)
    lines = yaml_text.splitlines(keepends=True)
    out: list[str] = []
    block: list[str] = []
    n = 0
    n_state = 0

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
        nonlocal n, n_state
        if not block:
            return
        text = "".join(block)
        if re.search(rf"^{fld}  state-second-order: (\S+)", text, re.M):
            n_state += 1
            # educt stays in the equation — nothing to rewrite
        else:
            m = re.search(rf"^{fld}  second-order: (\S+)", text, re.M)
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
                            sys.exit(f"geoschem_het_freeze: educt '{educt}' "
                                     f"is not a bare reactant token of "
                                     f"'{lhs}'")
                        ln = (f"{em.group(1)}{' + '.join(keep)}"
                              f"{em.group(3)}{drop_minus_educt(rhs, educt)}"
                              f"\n")
                    else:
                        om = re.match(rf"^{fld}order: (\d+)\s*$", ln)
                        if om is not None:
                            order = int(om.group(1))
                            if order < 2:
                                sys.exit(
                                    f"geoschem_het_freeze: second-order "
                                    f"row with order {order}: {ln!r}")
                            ln = f"{fld}order: {order - 1}\n"
                        elif ln.startswith(f"{pad}- equation:"):
                            sys.exit(
                                f"geoschem_het_freeze: second-order row "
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
    return "".join(out), n, n_state


def keep_second_order_educts(yaml_text: str, ind: int = 2) -> tuple[str, int, int]:
    """Fix ④ (2026-11-04) — the KEEPER twin of ``strip_second_order_educts``:
    same block scan, but the equation and ``order:`` lines stay EXACTLY as
    the converter emitted them (educt on the reactant side; the K_MT SO2+O3
    rows keep their ``- SALAAL/- SALCAL`` alkalinity-return product tokens)
    and only the het-params KEY is renamed ``second-order: X`` ->
    ``state-second-order: X`` — the P2 gas-educt-keeper schema (Julia
    ``GEOS_Chem_HetUptake.state_second_order`` / the fix-④ ``GEOS_Chem_KMT`` keeper
    flavor), so the educt is a STATE reactant the ODE evolves natively.
    All 42 rows use the DEFAULT kIIR1Ltd call orientation (mw_species gas
    limiting — verified at every Fortran call site), so NO ``kii-limiting``
    keys are minted.  Returns ``(text, n_renamed, n_state_total)`` where
    ``n_state_total`` counts every ``state-second-order:`` row after the
    rename (the 19 converter-native gas keepers + the 42 renamed = 61 on
    14.8.0) — the same pair of census numbers the strip pass reports."""
    fld = " " * (ind + 2)
    lines = yaml_text.splitlines(keepends=True)
    out: list[str] = []
    block: list[str] = []
    n_renamed = 0
    n_state = 0

    def flush() -> None:
        nonlocal n_renamed, n_state
        if not block:
            return
        text = "".join(block)
        m = re.search(rf"^{fld}  second-order: (\S+)", text, re.M)
        if m is not None:
            new: list[str] = []
            for ln in block:
                km = re.match(rf"^{fld}  second-order: (\S+)\s*$", ln)
                new.append(f"{fld}  state-second-order: {km.group(1)}\n"
                           if km is not None else ln)
            block[:] = new
            n_renamed += 1
        if re.search(rf"^{fld}  state-second-order: (\S+)", text, re.M) or m:
            n_state += 1
        out.extend(block)
        block.clear()

    for ln in lines:
        if ln.startswith(f"{' ' * ind}- equation:"):
            flush()
        block.append(ln)
    flush()
    return "".join(out), n_renamed, n_state


def flag_strip_collisions(yaml_text: str, ind: int = 2) -> tuple[str, int]:
    """The option-B strip can make two DISTINCT equations identical (the
    educt was the only difference: ``HOI + BrSALA => IBr`` vs
    ``HOI + BrSALC => IBr`` both become ``HOI => IBr``).  Cantera requires
    every row of an identical-equation group to carry ``duplicate: true``
    — the writer flags its own multi-channel splits, but not pairs that
    only collide AFTER the strip.  This pass inserts the flag (right after
    the equation line, matching the writer's layout) on collision-group
    members that lack it.  Returns (text, number of flags added)."""
    pad, fld = " " * ind, " " * (ind + 2)
    lines = yaml_text.splitlines(keepends=True)
    blocks: list[list[str]] = []
    block: list[str] = []
    for ln in lines:
        if ln.startswith(f"{pad}- equation:"):
            if block:
                blocks.append(block)
            block = []
        block.append(ln)
    if block:
        blocks.append(block)

    counts: Counter = Counter()
    for b in blocks:
        m = re.match(rf"^{pad}- equation: (.*)$", b[0].rstrip("\n"))
        if m is not None:
            counts[m.group(1)] += 1

    out: list[str] = []
    added = 0
    for b in blocks:
        m = re.match(rf"^{pad}- equation: (.*)$", b[0].rstrip("\n"))
        if (m is not None and counts[m.group(1)] > 1
                and not any(ln.startswith(f"{fld}duplicate:")
                            for ln in b)):
            out.append(b[0])
            out.append(f"{fld}duplicate: true\n")
            out.extend(b[1:])
            added += 1
        else:
            out.extend(b)
    return "".join(out), added


def _check(c: dict, dropped: Counter, n_stripped: int, n_state: int) -> None:
    problems = []
    for key, want in EXPECTED.items():
        if want is None or key in ("second_order_stripped",
                                   "state_second_order"):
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
    if dropped != Counter():
        problems.append(f"dropped families: {dict(dropped)}")
    if n_stripped != EXPECTED["second_order_stripped"]:
        problems.append(f"second-order strips: got {n_stripped}, pinned "
                        f"{EXPECTED['second_order_stripped']}")
    if n_state != EXPECTED["state_second_order"]:
        problems.append(f"state-second-order rows: got {n_state}, pinned "
                        f"{EXPECTED['state_second_order']} (educt kept)")
    if problems:
        sys.exit("geoschem_het_freeze: census mismatch — " + "; ".join(problems))


def _md5(path: str) -> str:
    with open(path, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def generate(keep_educts: bool = False) -> None:
    yaml_text = gtp.convert_mech(SOURCE_EQN, SOURCE_F90)
    hosted, tiers = gtp.host_photolysis(yaml_text)
    filtered, dropped = drop_unsupported_het(hosted)
    if keep_educts:
        stripped, n_renamed, n_state = keep_second_order_educts(filtered)
        n_stripped = 0
    else:
        stripped, n_stripped, n_state = strip_second_order_educts(filtered)
        n_renamed = 0
    flagged, n_flagged = flag_strip_collisions(stripped)
    if keep_educts and n_flagged:
        sys.exit("geoschem_het_freeze: keeper variant gained "
                 f"{n_flagged} duplicate flags — pre-strip equations must "
                 "not collide (the writer flags its own)")
    if gtp.DESC_ANCHOR not in flagged:
        sys.exit("geoschem_het_freeze: description anchor lost after filter")
    out = flagged.replace(gtp.DESC_ANCHOR, gtp.DESC_ANCHOR + PROVENANCE)
    with open(OUT_YAML, "w", encoding="utf-8") as f:
        f.write(out)

    c = gtp.census(OUT_YAML)      # same text-scan census as the gas freeze
    _check(c, dropped, n_stripped, n_state)
    het = c["custom_breakdown"]
    print(f"wrote {OUT_YAML}")
    print(f"  reactions {c['reactions']} = gas {c['reactions'] - sum(
        v for k, v in het.items() if k.startswith('gc-het'))} "
          f"+ uptake {het.get('gc-het-uptake', 0)} + K_MT "
          f"{het.get('gc-het-sulfate-seasalt', 0)} + halide "
          f"{het.get('gc-het-halide-uptake', 0)} + K_CLD "
          f"{het.get('gc-het-aqueous', 0)} + so2-mp "
          f"{het.get('gc-het-so2-mp', 0)} + cloud-mdl "
          f"{het.get('gc-het-cloud-mdl', 0)} "
          f"({n_stripped} aerosol-educt strips, {n_state} gas-educt "
          f"rows keep their educt, {n_flagged} strip-collision rows "
          f"duplicate-flagged, {n_renamed} rows renamed to "
          f"state-second-order); species {c['species']}; "
          f"duplicate {c['duplicate']}; negative-A {c['negative-A']}")
    print(f"  photo tiers {dict(tiers)}; dropped {dict(dropped)}")
    print(f"  md5 {_md5(OUT_YAML)}")


def main(argv: list[str] | None = None) -> None:
    import argparse

    parser = argparse.ArgumentParser(
        description="Freeze the GEOS-Chem fullchem het box-suite mechanism")
    parser.add_argument(
        "--family", default="geoschem_14.5.0",
        help="Vendored origin family (default geoschem_14.5.0)",
    )
    parser.add_argument(
        "--keep-educts", action="store_true",
        help="Fix 4 keeper variant (14.8.0 only): the 42 option-B rows keep "
             "their educt as a state reactant (state-second-order schema) "
             "-> mechanisms/geoschem_14.8.0/"
             "geoschem_fullchem_het_1480_unstripped.yaml; the shipped "
             "YAMLs and their byte gates are untouched",
    )
    args = parser.parse_args(argv)
    set_family(args.family)
    global OUT_YAML, EXPECTED, PROVENANCE
    if args.keep_educts:
        if args.family != "geoschem_14.8.0":
            sys.exit("geoschem_het_freeze: --keep-educts is the 14.8.0 "
                     "keeper variant only")
        OUT_YAML = VARIANT_OUT_YAML
        EXPECTED = _expected_het_1480_unstripped()
        PROVENANCE = VARIANT_PROVENANCE
    generate(keep_educts=args.keep_educts)
    # byte-reproducibility gate: regenerate in-memory and md5-compare
    yaml_text = gtp.convert_mech(SOURCE_EQN, SOURCE_F90)
    hosted, _ = gtp.host_photolysis(yaml_text)
    filtered, _ = drop_unsupported_het(hosted)
    if args.keep_educts:
        stripped, _, _ = keep_second_order_educts(filtered)
    else:
        stripped, _, _ = strip_second_order_educts(filtered)
    flagged, _ = flag_strip_collisions(stripped)
    out = flagged.replace(gtp.DESC_ANCHOR, gtp.DESC_ANCHOR + PROVENANCE)
    again = hashlib.md5(out.encode("utf-8")).hexdigest()
    if again != _md5(OUT_YAML):
        sys.exit("geoschem_het_freeze: regeneration not byte-reproducible")
    print("byte-reproducible: OK")


if __name__ == "__main__":
    main()
