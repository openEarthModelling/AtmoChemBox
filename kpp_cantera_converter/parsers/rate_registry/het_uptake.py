"""Hand-authored physics lookup table for the 27 ``gc-het-uptake`` functions.

Design decision (2026-10-30): the GEOS-Chem heterogeneous rate functions carry
their physics parameters hardcoded in Fortran bodies.  There are only ~60 of
them, so instead of a Fortran-parsing extractor we transcribe the bodies ONCE,
by hand, into this table.  The extractor merges mechanism-specific literals
(gamma, srMw) from the KPP call site; everything else ships in the YAML
``het-params`` section.  The runtime (Julia GEOS_Chem_Het.jl) evaluates the
schema — it never sees the Fortran.

Ground truth: ``origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90`` (all 27
bodies), ``rateLawUtilFuncs.F90`` (Ars_L1k :77, kIIR1Ltd :98, CloudHet :142),
``fullchem.eqn`` het block (call sites, :1694-1794).

Schema (the Julia-port contract)
--------------------------------

Per-function table entry:

  ``mw``         species key into HET_MW (fixed by the function), or
                 ``"@srMw"`` — take the species from ``SR_MW(ind_X)`` in
                 raw call arg 0 (VOC/I*/GLYX/MGLY/IEPOX families).
                 Runtime uses ``srMw = sqrt(mw)`` (g/mol; Fortran comment
                 rateLawUtilFuncs.F90:161).
  ``terms``      additive rate contributions (see below)
  ``gates``      function-level guards: ``"troposphere"`` (0 if stratBox),
                 ``"stratosphere"`` (0 unless stratBox), ``"rh>=35"``
                 (0 unless RELHUM >= 35 = CRITRH), ``"rh>=50"`` (0 unless
                 RELHUM >= 50 = RH_50_PERCENT — the 14.8.0 SO2uptkby* rows)
  ``second-order``  educt species name — the Fortran wraps the 1st-order k in
                 ``kIIR1Ltd(C(gas), C(educt), k)`` turning the KPP row into a
                 2nd-order rate (guards: concEduct < 1 -> 0; HET_MIN_LIFE
                 1e-3 s floor).  The educt is PRESCRIBED (option B): stripped
                 from the equation at freeze, read from
                 HetScenario.educt_conc.
  ``state-second-order``  (P2/P4) gas-educt species name that STAYS a state
                 reactant (order 2): the kIIR1Ltd fold refreshes per tick
                 from the STATE educt concentration, row lowers as
                 ``k_K2 · [gas] · [educt]``.
  ``kii-limiting``   which species is kIIR1Ltd's LIMITING first argument:
                 ``"mw-species"`` (default — the halide rows:
                 ``kIIR1Ltd(C(mw), C(educt), k)``) or ``"educt"`` (the 14.8.0
                 SO2uptkby* rows: ``kIIR1Ltd(C(educt), C(mw=SO2), k)`` — SO2
                 is the abundant educt argument).  The floor caps divide by a
                 different species, so the order is NOT interchangeable.

Term forms:

  * aerosol surface: ``{"surfaces": [DU1..DU7,SUL,BKC,ORC,SSA,SSC,SLA,IIC,ACL],
     "gamma": <form>, "clear": true?, "scale": <field>?, "gate": <field>?,
     "kheti": <index>?}`` — each surface contributes
     ``Ars_L1k(xArea(S) [·ClearFr] [·scale-field], xRadi(S), gamma, srMw)``;
     ``kheti`` replaces Ars_L1k with the direct rate ``xArea(S)*KHETI_SLA(i)``
     (stratospheric liquid aerosol lookup).  ``ACL`` is the derived
     acidified fine sea-salt Cl surface (aClArea/aClRadi).
  * cloud: ``{"cloud": {"gamLiq": <form>, "gamIce": <form>, "brLiq": 0..1 or
     field, "brIce": ...}}`` — CloudHet entrainment-limited uptake
     (Holmes et al. 2019); gamma forms allowed, branch ratios may name a
     state field (e.g. ``frac_Br_CldA``).
  * N2O5 coating: ``{"n2o5-inorgorg": {"geometry": "SNA_ORG"|"SSC",
     "mode": "hno3"|"clno2", "y-scale": 0.25|1.0}, "clear": true?}`` —
     McDuffie 2018 reactor; ``mode="hno3"`` contributes
     ``k_tmp*(1 - y-scale*Y_ClNO2)``, ``mode="clno2"`` contributes
     ``k_tmp*y-scale*Y_ClNO2`` where ``k_tmp = Ars_L1k(ClearFr*SA, Rp,
     gamma, srMw)``.

Gamma forms:

  * ``{"const": v}``
  * ``{"T": [A, b]}``          -> ``A*exp(b/T)``                (HBr)
  * ``{"T2": [A, b0, b1, b2]}`` -> ``A*exp(b0 + b1/T + b2/T^2)`` (N2O5 cloud)
  * ``{"Tlin": [a, b]}``        -> ``max(a*T + b, 0)``           (IONO2/SUL)
  * ``{"day-night": [day, night]}`` -> SUNCOS > 0 ? day : night  (GLYX)
  * ``{"rh": [[40, lo], [70, hi]]}`` -> piecewise-linear in RELHUM [%],
    clamped flat outside the anchors                           (NO2 sea salt)
  * ``{"rh-step": [split, lo, hi]}``                            (NO3/BKC)
  * ``{"ice-nat": [ice, nat]}``  -> natSurface ? nat : ice       (IIC terms)
  * ``{"ref": "gamma_HO2"}``     -> scenario parameter
  * ``{"lin": [a, field]}``      -> ``a * state[field]``        (OH: 0.04*Cl)
  * ``{"@raw": i}``              -> Fortran float literal at RAW call
    position i (``0.02_dp``, ``5.0E-3_dp`` — the function-call parser
    yields ``None`` for kind-suffixed literals, so numeric args are empty;
    resolved to ``{"const": v}`` by the extractor; I*/VOC gammas)
  * ``{"from": <kernel>, ...}``  -> gamma kernel: ``"gam-no3"``
    (Schwartz bulk, inputs ``water``/``conc``), ``"gam-o3-br"`` (inputs
    ``radius``/``conc``), ``"epox"`` (Gaston 2014, ``do-scale`` flag).
    Implemented in the Julia runtime (4-kernel taxonomy: ars-l1k,
    cloud-het, reactive-gamma, n2o5-inorgorg).
"""

from __future__ import annotations

import re
from copy import deepcopy

from .base import GCRateFunction

# ---------------------------------------------------------------------------
# Molecular weights [g/mol] of every species appearing in a gc-het-uptake call
# (species_database.yml; O3 via the &O3properties anchor).  srMw = sqrt(mw).
# ---------------------------------------------------------------------------

HET_MW: dict[str, float] = {
    "HO2": 33.01, "NO2": 46.01, "NO3": 62.01, "N2O5": 108.02,
    "OH": 17.01, "O3": 48.00, "HBr": 80.91, "IONO2": 188.91,
    "HI": 127.91, "HOI": 143.89, "I2O2": 285.80, "I2O3": 301.80,
    "I2O4": 317.80, "IONO": 172.91,
    "GLYX": 58.04, "MGLY": 72.07, "PYAC": 88.07, "SO2": 64.04,
    "IEPOXA": 106.14, "IEPOXB": 106.14, "IEPOXD": 106.14,
    "HMML": 102.10, "ICHE": 116.13,
    "LVOC": 154.19, "MVKN": 149.12, "R4N2": 119.10,
    # gc-het-halide-uptake species (het_halide.py; species_database.yml)
    "BrNO3": 141.91, "ClNO2": 81.45, "ClNO3": 97.45,
    "HOCl": 52.45, "HOBr": 96.91,
    "MONITS": 215.28, "MONITU": 215.28, "HONIT": 215.00,
    "IHN1": 147.15, "IHN2": 147.15, "IHN3": 147.15, "IHN4": 147.15,
    "INPD": 163.15, "INPB": 163.15, "IDN": 192.15, "ITCN": 195.15,
    "ITHN": 197.17, "MCRHNB": 149.11, "MCRHN": 149.11, "NPHEN": 139.11,
}

# The 14 aerosol surface bins + the derived acidified fine sea-salt surface.
DUST_SURFACES = ["DU1", "DU2", "DU3", "DU4", "DU5", "DU6", "DU7"]

# ---------------------------------------------------------------------------
# The lookup table — one entry per gc-het-uptake function, transcribed by hand
# from fullchem_RateLawFuncs.F90.  Fortran line refs in comments.
# ---------------------------------------------------------------------------

UPTAKE_TABLE: dict[str, dict] = {

    # HO2uptk1stOrd (:1461) — 12 bins, gamma_HO2 scenario parameter
    "HO2uptk1stOrd": {
        "mw": "HO2",
        "terms": [
            {"surfaces": DUST_SURFACES + ["SUL", "BKC", "ORC", "SSA", "SSC"],
             "gamma": {"ref": "gamma_HO2"}},
        ],
    },

    # NO2uptk1stOrdAndCloud (:2928)
    "NO2uptk1stOrdAndCloud": {
        "mw": "NO2",
        "terms": [
            {"surfaces": DUST_SURFACES, "gamma": {"const": 1.0e-8}},
            {"surfaces": ["SUL"], "gamma": {"const": 5.0e-6}},
            {"surfaces": ["BKC"], "gamma": {"const": 1.0e-4}},
            {"surfaces": ["ORC"], "gamma": {"const": 1.0e-6}},
            {"surfaces": ["SSA", "SSC"],
             "gamma": {"rh": [[40.0, 1.0e-8], [70.0, 1.0e-4]]}},
            {"surfaces": ["SLA", "IIC"], "gamma": {"const": 1.0e-4}},
            {"cloud": {"gamLiq": {"const": 1.0e-8}, "gamIce": {"const": 0.0},
                       "brLiq": 1.0, "brIce": 0.0}},
        ],
    },

    # NO3uptk1stOrdAndCloud (:3017)
    "NO3uptk1stOrdAndCloud": {
        "mw": "NO3",
        "terms": [
            {"surfaces": DUST_SURFACES, "gamma": {"const": 0.01}},
            {"surfaces": ["BKC"], "gamma": {"rh-step": [50.0, 2.0e-4, 1.0e-3]}},
            {"surfaces": ["ORC"], "gamma": {"const": 5.0e-3}},
            {"surfaces": ["SLA", "IIC"], "gamma": {"const": 0.1}},
            {"cloud": {"gamLiq": {"const": 2.0e-3}, "gamIce": {"const": 1.0e-3},
                       "brLiq": 1.0, "brIce": 1.0}},
        ],
    },

    # NO3hypsisClonSALA/SALC (:3060/:3081) — Gam_NO3 kernel (Schwartz bulk)
    "NO3hypsisClonSALA": {
        "mw": "NO3",
        "terms": [
            {"surfaces": ["ACL"], "clear": True,
             "gamma": {"from": "gam-no3", "scale": 0.01,
                       "water": "AWATER_FINE", "conc": "Cl_conc_SSA"}},
        ],
    },
    "NO3hypsisClonSALC": {
        "mw": "NO3",
        "terms": [
            {"surfaces": ["SSC"], "clear": True,
             "gamma": {"from": "gam-no3", "scale": 0.01,
                       "water": "AWATER_COARSE", "conc": "Cl_conc_SSC"}},
        ],
    },

    # N2O5uptkByH2O (:2583) — 7 surfaces + 2 coating channels + SLA + IIC
    "N2O5uptkByH2O": {
        "mw": "N2O5",
        "terms": [
            {"surfaces": DUST_SURFACES, "gamma": {"const": 0.02}, "clear": True},
            {"n2o5-inorgorg": {"geometry": "SNA_ORG", "mode": "hno3",
                               "y-scale": 0.25}, "clear": True},
            {"surfaces": ["BKC"], "gamma": {"const": 5.0e-3}, "clear": True},
            {"n2o5-inorgorg": {"geometry": "SSC", "mode": "hno3",
                               "y-scale": 1.0}, "clear": True},
            {"surfaces": ["SLA"], "kheti": 1},
            {"surfaces": ["IIC"], "gamma": {"ice-nat": [0.02, 4.0e-4]},
             "clear": True},
        ],
        "second-order": "H2O",
    },

    # N2O5uptkByStratHCl (:2899) — stratospheric boxes only
    "N2O5uptkByStratHCl": {
        "mw": "N2O5",
        "gates": ["stratosphere"],
        "terms": [
            {"surfaces": ["SLA"], "kheti": 2},
            {"surfaces": ["IIC"], "gamma": {"ice-nat": [0.03, 3.0e-3]}},
        ],
        "second-order": "HCl",
    },

    # N2O5uptkByCloud (:2881) — JPL 2015 T^2 gamma, gamma(ice) = 0.02
    "N2O5uptkByCloud": {
        "mw": "N2O5",
        "terms": [
            {"cloud": {"gamLiq": {"T2": [0.03 / 0.019, -25.5265, 9283.76,
                                         -851801.0]},
                       "gamIce": {"const": 0.02}, "brLiq": 1.0, "brIce": 1.0}},
        ],
    },

    # N2O5uptkBySALACl/SALCCl (:2643/:2672) — ClNO2 yield channel
    "N2O5uptkBySALACl": {
        "mw": "N2O5",
        "gates": ["troposphere"],
        "terms": [
            {"n2o5-inorgorg": {"geometry": "SNA_ORG", "mode": "clno2",
                               "y-scale": 0.25}, "clear": True},
        ],
        "second-order": "SALACL",
    },
    "N2O5uptkBySALCCl": {
        "mw": "N2O5",
        "gates": ["troposphere"],
        "terms": [
            {"n2o5-inorgorg": {"geometry": "SSC", "mode": "clno2",
                               "y-scale": 1.0}, "clear": True},
        ],
        "second-order": "SALCCL",
    },

    # OHuptkBySALACl/SALCCl (:3244/:3263) — gamma = 0.04 * [Cl-] (Knipping)
    "OHuptkBySALACl": {
        "mw": "OH",
        "gates": ["troposphere"],
        "terms": [
            {"surfaces": ["ACL"], "gamma": {"lin": [0.04, "Cl_conc_SSA"]}},
        ],
        "second-order": "SALACL",
    },
    "OHuptkBySALCCl": {
        "mw": "OH",
        "gates": ["troposphere"],
        "terms": [
            {"surfaces": ["SSC"], "gamma": {"lin": [0.04, "Cl_conc_SSC"]}},
        ],
        "second-order": "SALCCL",
    },

    # O3uptkByHBr/BrSALA/BrSALC (:3126/:3140/:3167) — Gamma_O3_Br kernel.
    # All three route through O3uptkByBrInTropCloud (:3106), which exits on
    # stratBox — every row carries the troposphere gate.
    "O3uptkByHBr": {
        "mw": "O3",
        "gates": ["troposphere"],
        "terms": [
            {"cloud": {"gamLiq": {"from": "gam-o3-br", "radius": "rLiq",
                                  "conc": "Br_conc_Cld"},
                       "gamIce": {"const": 0.0},
                       "brLiq": "frac_Br_CldG", "brIce": 0.0}},
        ],
        "second-order": "HBr",
    },
    "O3uptkByBrSALA": {
        "mw": "O3",
        "gates": ["troposphere"],
        "terms": [
            {"cloud": {"gamLiq": {"from": "gam-o3-br", "radius": "rLiq",
                                  "conc": "Br_conc_Cld"},
                       "gamIce": {"const": 0.0},
                       "brLiq": "frac_Br_CldA", "brIce": 0.0}},
            {"surfaces": ["ACL"], "clear": True, "scale": "f_Acid_SSA",
             "gate": "SSA_is_Acid",
             "gamma": {"from": "gam-o3-br", "conc": "Br_conc_SSA"}},
        ],
        "second-order": "BrSALA",
    },
    "O3uptkByBrSALC": {
        "mw": "O3",
        "gates": ["troposphere"],
        "terms": [
            {"cloud": {"gamLiq": {"from": "gam-o3-br", "radius": "rLiq",
                                  "conc": "Br_conc_Cld"},
                       "gamIce": {"const": 0.0},
                       "brLiq": "frac_Br_CldC", "brIce": 0.0}},
            {"surfaces": ["SSC"], "clear": True, "scale": "f_Acid_SSC",
             "gate": "SSC_is_Acid",
             "gamma": {"from": "gam-o3-br", "conc": "Br_conc_SSC"}},
        ],
        "second-order": "BrSALC",
    },

    # HBrUptkBySALA/SALC (:1423/:1440) — gamma = 1.3e-8*exp(4290/T)
    "HBrUptkBySALA": {
        "mw": "HBr",
        "gates": ["troposphere"],
        "terms": [
            {"surfaces": ["ACL"], "clear": True,
             "gamma": {"T": [1.3e-8, 4290.0]}},
        ],
    },
    "HBrUptkBySALC": {
        "mw": "HBr",
        "gates": ["troposphere"],
        "terms": [
            {"surfaces": ["SSC"], "clear": True,
             "gamma": {"T": [1.3e-8, 4290.0]}},
        ],
    },

    # I uptake (:2371-:2458) — srMw + gamma from call args
    "IuptkBySulf1stOrd": {
        "mw": "@srMw",
        "terms": [
            {"surfaces": ["SUL", "SLA"], "gamma": {"@raw": 1}},
        ],
    },
    "IuptkBySALA1stOrd": {
        "mw": "@srMw",
        "gates": ["troposphere"],
        "terms": [{"surfaces": ["SSA"], "gamma": {"@raw": 1}}],
    },
    "IuptkBySALC1stOrd": {
        "mw": "@srMw",
        "gates": ["troposphere"],
        "terms": [{"surfaces": ["SSC"], "gamma": {"@raw": 1}}],
    },
    "IuptkByAlkSALA1stOrd": {
        "mw": "@srMw",
        "gates": ["troposphere"],
        "terms": [{"surfaces": ["SSA"], "gamma": {"@raw": 1},
                   "scale": "f_Alk_SSA", "gate": "SSA_is_Alk"}],
    },
    "IuptkByAlkSALC1stOrd": {
        "mw": "@srMw",
        "gates": ["troposphere"],
        "terms": [{"surfaces": ["SSC"], "gamma": {"@raw": 1},
                   "scale": "f_Alk_SSC", "gate": "SSC_is_Alk"}],
    },

    # IONO2uptkByH2O (:2544) — T-linear gamma on SUL, NAT switch on IIC
    "IONO2uptkByH2O": {
        "mw": "IONO2",
        "terms": [
            {"surfaces": ["SUL"], "clear": True,
             "gamma": {"Tlin": [0.0021, -0.561]}},
            {"surfaces": ["SLA"], "kheti": 6},
            {"surfaces": ["IIC"], "clear": True,
             "gamma": {"ice-nat": [0.3, 1.0e-3]}},
            {"cloud": {"gamLiq": {"const": 0.01}, "gamIce": {"const": 0.01},
                       "brLiq": 1.0, "brIce": 1.0}},
        ],
        "second-order": "H2O",
    },

    # GLYX/MGLY/IEPOX/VOC (:3286-:3457) — RH-gated sulfate/coating uptake
    "GLYXuptk1stOrd": {
        "mw": "@srMw",
        "gates": ["rh>=35"],
        "terms": [
            {"surfaces": ["SUL"], "gamma": {"day-night": [4.4e-3, 8.0e-6]}},
        ],
    },
    "MGLYuptk1stOrd": {
        "mw": "@srMw",
        "gates": ["rh>=35"],
        "terms": [
            {"surfaces": ["SUL"], "gamma": {"const": 3.6e-7}},
        ],
    },
    "IEPOXuptk1stOrd": {
        "mw": "@srMw",
        "gates": ["rh>=35"],
        "terms": [
            {"surfaces": ["SUL"],
             "gamma": {"from": "epox", "do-scale": "@raw"}},
        ],
    },
    "VOCuptk1stOrd": {
        "mw": "@srMw",
        "gates": ["rh>=35"],
        "terms": [
            {"surfaces": ["SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC"],
             "gamma": {"@raw": 1}},
        ],
    },

    # SO2 aerosol-multiphase uptake (:1195-:1315, 14.8.0) — Travis2025.
    # Every row: the SUL(8) + ORC(10) resistor pair behind the rh>=50 gate
    # (RH_50_PERCENT = 50), srMw = SR_MW(ind_SO2), gamma a scenario
    # parameter.  The 4 limited-educt variants then fold
    # kIIR1Ltd(C(ind_educt), C(ind_SO2), k) — NOTE the inversion vs the
    # halide rows: the LIMITING first argument is the co-reactant, SO2 is
    # the abundant educt (kii-limiting: educt).  The co-reactants are real
    # gas tracers -> state-second-order (order 2, educt kept in the
    # equation); TMIO2 has no co-reactant (the {+O2} brace is a comment).
    "SO2uptkbyTMIO2": {
        "mw": "SO2",
        "gates": ["rh>=50"],
        "terms": [
            {"surfaces": ["SUL", "ORC"], "gamma": {"ref": "gamma_SO2_TMI"}},
        ],
    },
    "SO2uptkbyH2O2": {
        "mw": "SO2",
        "gates": ["rh>=50"],
        "terms": [
            {"surfaces": ["SUL", "ORC"], "gamma": {"ref": "gamma_SO2_H2O2"}},
        ],
        "state-second-order": "H2O2",
        "kii-limiting": "educt",
    },
    "SO2uptkbyO3": {
        "mw": "SO2",
        "gates": ["rh>=50"],
        "terms": [
            {"surfaces": ["SUL", "ORC"], "gamma": {"ref": "gamma_SO2_O3"}},
        ],
        "state-second-order": "O3",
        "kii-limiting": "educt",
    },
    "SO2uptkbyNO2": {
        "mw": "SO2",
        "gates": ["rh>=50"],
        "terms": [
            {"surfaces": ["SUL", "ORC"], "gamma": {"ref": "gamma_SO2_NO2"}},
        ],
        "state-second-order": "NO2",
        "kii-limiting": "educt",
    },
    "SO2uptkbyCH2O": {
        "mw": "SO2",
        "gates": ["rh>=50"],
        "terms": [
            {"surfaces": ["SUL", "ORC"], "gamma": {"ref": "gamma_SO2_CH2O"}},
        ],
        "state-second-order": "CH2O",
        "kii-limiting": "educt",
    },
}


# ---------------------------------------------------------------------------
# Extractor: table entry + call-site literals -> het-params dict
# ---------------------------------------------------------------------------

_SR_MW_RE = re.compile(r"SR_MW\s*\(\s*ind_([A-Za-z0-9_]+)\s*\)")

# Fortran real literal: optional sign, digits with optional decimal point,
# optional E/D exponent, optional _kind suffix (e.g. "5.0E-3_dp", ".10_dp")
_FORTRAN_FLOAT_RE = re.compile(
    r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?)\s*_[A-Za-z]\w*\s*$"
    r"|^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?)\s*$")


def _parse_fortran_float(s: str, function_name: str, i: int) -> float:
    """Parse a Fortran real literal ('0.02_dp', '5.0E-3_dp', '1.0')."""
    m = _FORTRAN_FLOAT_RE.match(s)
    if m is None:
        raise ValueError(
            f"{function_name}: raw arg {i} is not a Fortran real "
            f"literal: {s!r}")
    tok = m.group(1) or m.group(2)
    return float(tok.replace("d", "e").replace("D", "E"))


def _resolve_mw(spec: str, raw_args, function_name: str) -> tuple[float, str]:
    """Resolve the mw-species — fixed by the table or from SR_MW(ind_X)."""
    if spec == "@srMw":
        if not raw_args:
            raise ValueError(
                f"{function_name}: mw comes from SR_MW(ind_X) but no raw "
                "args were passed (rate_solver must forward raw_args)")
        m = _SR_MW_RE.search(raw_args[0])
        if m is None:
            raise ValueError(
                f"{function_name}: cannot parse SR_MW(ind_X) from raw "
                f"arg 0: {raw_args[0]!r}")
        species = m.group(1)
        if species not in HET_MW:
            raise ValueError(
                f"{function_name}: species {species} missing from HET_MW "
                "lookup — add its MW_g from species_database.yml")
        return HET_MW[species], species
    return HET_MW[spec], spec


def _resolve_gamma(gamma: dict, raw_args, function_name: str) -> dict:
    """Resolve placeholder gamma bindings against the call site, in place."""
    if "@raw" in gamma:
        i = gamma["@raw"]
        if not raw_args or i >= len(raw_args):
            raise ValueError(
                f"{function_name}: gamma literal at raw arg {i} missing "
                f"from call: raw_args={raw_args!r}")
        val = _parse_fortran_float(raw_args[i], function_name, i)
        gamma.clear()
        gamma["const"] = val
    if gamma.get("do-scale") == "@raw":
        # IEPOXuptk1stOrd(srMw, doScale, H): .TRUE. only for HMML
        gamma["do-scale"] = bool(
            raw_args and len(raw_args) > 1
            and raw_args[1].strip().upper().startswith(".TRUE"))
    return gamma


def _make_uptake_extractor(function_name: str) -> GCRateFunction:
    """Create the table-driven GCRateFunction for one uptake function."""
    spec = UPTAKE_TABLE[function_name]

    def _extract(args, raw_args=None, _coef=1.0) -> dict:
        mw, species = _resolve_mw(spec["mw"], raw_args, function_name)
        params: dict = {
            "cantera_type": "custom-rate",
            "class": "gc-het-uptake",
            "function_name": function_name,
            "mw": mw,
            "mw-species": species,
        }
        terms = deepcopy(spec["terms"])
        for term in terms:
            if "gamma" in term:
                _resolve_gamma(term["gamma"], raw_args, function_name)
            if "cloud" in term:
                for key in ("gamLiq", "gamIce"):
                    if key in term["cloud"]:
                        _resolve_gamma(term["cloud"][key], raw_args,
                                       function_name)
        params["terms"] = terms
        # order-2 row flavors ride as-is: "second-order" (option-B prescribed
        # educt, stripped at freeze) / "state-second-order" (P2/P4 gas educt,
        # kept in the equation) / "kii-limiting" (kIIR1Ltd's first argument)
        for key in ("gates", "second-order", "state-second-order",
                    "kii-limiting"):
            if key in spec:
                params[key] = deepcopy(spec[key])
        return params

    return GCRateFunction(
        name=function_name,
        arg_names=[],  # physics lives in the table; call args merged above
        cantera_type="custom-rate",
        extract_params=_extract,
        wants_raw=True,
    )
