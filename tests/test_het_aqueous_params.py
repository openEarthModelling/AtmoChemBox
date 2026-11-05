"""Cross-language parity tests for the gc-het-aqueous family (K_CLD).

Unlike the other het families the converter emits NO physics — the schema is
the flat ``gc-het-aqueous`` class plus ``index`` (heterogeneous.py
``_extract_k_cld``); every constant lives in the Fortran body of
AQCHEM_SO2 (fullchem_SulfurChemFuncs.F90 :3272-3541), transcribed into the
Julia runtime (GEOS_Chem_Het.GEOS_Chem_KCld).  This file pins that transcription:

  1. the schema evaluator — the Julia runtime contract: the SET_SO2 entry
     gate (:1069, plus the H⁺ > 0 division guard) resolves the whole
     AQCHEM_SO2 chain per refresh tick; gate-off → every chain parameter 0
     → the pure-product RHS folds structural zero.  Row 6's ÷[SO2]
     compensation (SDE 2023-10-21) rides its own refreshed 1/[SO2] knob,
     0 on gate-off (never 0·Inf).
  2. the Fortran reference — direct transcription of the .F90 body flow,
     independent of how the runtime groups the factors.

Both return the ROW CONSTANT (the coefficient the equation's mass action
multiplies).  The sampled states mirror the Julia suite's KCLD_ST 1:1 —
same numbers, so a cross-language disagreement localizes to one language.
"""

import math

import pytest

from kpp_cantera_converter.parsers.rate_registry import lookup_function

# ══════════════════════════════════════════════════════════════════════
# Fortran reference — fullchem_SulfurChemFuncs.F90, straight-line
# ══════════════════════════════════════════════════════════════════════

R_AQ = 0.08205          # AQCHEM_SO2's own :3272 parameter (≠ RGASLATM)
DOH = 1.0e-19           # :3273  [M cm³/molec]
MINDAT_VV = 1.0e-20     # SET_SO2 SO2 floor :932 [v/v]


def ref_k_cld(index, st):
    """SET_SO2 gate → AQCHEM_SO2 intermediates → K_CLD(index) (:1355)."""
    cnv = 1.0 / st["NUMDEN"]
    h = st["phCloud"]
    if not (st["CldFr"] > 1.0e-4 and st["T"] > 258.0
            and st["LWC"] > 1.0e-20 and h > 0.0
            and st["C"]["SO2"] * cnv > MINDAT_VV):
        return 0.0
    t, p, lwc, fc = st["T"], st["P_atm"], st["LWC"], st["CldFr"]
    tref = 298.15 / t - 1.0
    ks1 = 1.30e-2 * math.exp(6.75 * tref)
    ks2 = 6.31e-8 * math.exp(5.05 * tref)
    xso2aq = 1.0 / (1.0 + ks1 / h + ks1 * ks2 / (h * h))
    xhso3 = 1.0 / (1.0 + h / ks1 + ks2 / h)
    xso3 = 1.0 / (1.0 + h / ks2 + h * h / (ks1 * ks2))
    hcso2 = 1.22 * math.exp(10.55 * tref)
    fhcso2 = hcso2 * (1.0 + ks1 / h + ks1 * ks2 / (h * h))
    xso2g = 1.0 / (1.0 + fhcso2 * R_AQ * t * lwc)
    # HSO3- + H2O2: plain HCSO2, NOT FHCSO2 (doc-vs-Fortran discrepancy 1)
    kh2o2 = 6.31e14 * math.exp(-4760.0 / t)
    kh1 = 2.20e-12 * math.exp(-12.52 * tref)
    hch2o2 = 7.45e4 * math.exp(22.21 * tref)
    fhch2o2 = hch2o2 * (1.0 + kh1 / h)
    xh2o2g = 1.0 / (1.0 + fhch2o2 * R_AQ * t * lwc)
    kaqh2o2 = (kh2o2 * ks1 * fhch2o2 * hcso2 * xh2o2g * xso2g
               * p * lwc * R_AQ * t)
    ko0 = 2.40e4
    ko1 = 3.49e12 * math.exp(-4830.0 / t)
    ko2 = 7.32e14 * math.exp(-4030.0 / t)
    hco3 = 1.13e-2 * math.exp(8.51 * tref)
    xo3g = 1.0 / (1.0 + hco3 * R_AQ * t * lwc)
    kaqo3 = ((ko0 * xso2aq + ko1 * xhso3 + ko2 * xso3) * fhcso2 * xso2g
             * p * hco3 * xo3g * lwc * R_AQ * t)
    kaqo2 = (fhcso2 * xso2g
             * (750.0 * st["MnII"] + 2600.0 * st["FeIII"]
                + 1.0e10 * st["MnII"] * st["FeIII"]) * lwc * R_AQ * t)
    khcho1 = 7.9e2 * math.exp(-16.44 * tref)
    khcho2 = 2.5e7 * math.exp(-6.04 * tref)
    khc1 = 2.53e3 * math.exp(13.48 * tref)
    hchcho = 2.5 * math.exp(21.6 * tref)
    # KaqHCHO carries the HCHO Henry factors P·HCHCHO·XHCHOg (discrepancy 2)
    xhchog = 1.0 / (1.0 + hchcho * (1.0 + khc1) * R_AQ * t * lwc)
    kaqhcho = ((khcho1 * xhso3 + khcho2 * xso3) * fhcso2 * xso2g * p
               * hchcho * xhchog * lwc * R_AQ * t)
    khms = 3.6e3 * math.exp(-15.09 * tref)
    kw1 = 1.0e-14 * math.exp(-22.51 * tref)
    if index == 1:
        return kaqh2o2 * fc * cnv
    if index == 2:
        return kaqo3 * fc * cnv
    if index == 3:
        return kaqo2 * fc               # [1/s] — no P, no CNVFAC
    if index == 4:
        return kaqhcho * fc * cnv
    if index == 5:
        return khms * (kw1 / h) * 0.7 * fc      # 70 % cloud-scavenged
    return 2.65e8 * math.exp(-5.03 * tref) * DOH * 0.7 * fc / st["C"]["SO2"]


# ══════════════════════════════════════════════════════════════════════
# Schema evaluator — the Julia GEOS_Chem_KCld refresh contract
# ══════════════════════════════════════════════════════════════════════

def _chain(st):
    """The per-tick chain (GEOS_Chem_Het._kcl_chain): None on gate-off —
    every row's parameters then refresh to 0 and the pure-product RHS
    folds structural zero (the gate can only zero RESOLVED intermediates,
    never raw inputs: an H⁺ = 0 param inside an RHS division is Inf)."""
    cnv = 1.0 / st["NUMDEN"]
    h = st["phCloud"]
    so2 = st["C"]["SO2"]
    if not (st["CldFr"] > 1.0e-4 and st["T"] > 258.0
            and st["LWC"] > 1.0e-20 and h > 0.0
            and so2 * cnv > MINDAT_VV):
        return None
    t, p, lwc, fc = st["T"], st["P_atm"], st["LWC"], st["CldFr"]
    tref = 298.15 / t - 1.0
    ks1 = 1.30e-2 * math.exp(6.75 * tref)
    ks2 = 6.31e-8 * math.exp(5.05 * tref)
    hinv = 1.0 / h
    xso2aq = 1.0 / (1.0 + ks1 * hinv + ks1 * ks2 * hinv * hinv)
    xhso3 = 1.0 / (1.0 + h / ks1 + ks2 * hinv)
    xso3 = 1.0 / (1.0 + h / ks2 + h * h / (ks1 * ks2))
    hcso2 = 1.22 * math.exp(10.55 * tref)
    fhcso2 = hcso2 * (1.0 + ks1 * hinv + ks1 * ks2 * hinv * hinv)
    rt = R_AQ * t
    xso2g = 1.0 / (1.0 + fhcso2 * rt * lwc)
    kh2o2 = 6.31e14 * math.exp(-4760.0 / t)
    kh1 = 2.20e-12 * math.exp(-12.52 * tref)
    hch2o2 = 7.45e4 * math.exp(22.21 * tref)
    fhch2o2 = hch2o2 * (1.0 + kh1 * hinv)
    xh2o2g = 1.0 / (1.0 + fhch2o2 * rt * lwc)
    ko0 = 2.40e4
    ko1 = 3.49e12 * math.exp(-4830.0 / t)
    ko2 = 7.32e14 * math.exp(-4030.0 / t)
    hco3 = 1.13e-2 * math.exp(8.51 * tref)
    xo3g = 1.0 / (1.0 + hco3 * rt * lwc)
    metcat = (750.0 * st["MnII"] + 2600.0 * st["FeIII"]
              + 1.0e10 * st["MnII"] * st["FeIII"])
    khcho1 = 7.9e2 * math.exp(-16.44 * tref)
    khcho2 = 2.5e7 * math.exp(-6.04 * tref)
    khc1 = 2.53e3 * math.exp(13.48 * tref)
    hchcho = 2.5 * math.exp(21.6 * tref)
    xhchog = 1.0 / (1.0 + hchcho * (1.0 + khc1) * rt * lwc)
    khms = 3.6e3 * math.exp(-15.09 * tref)
    kw1 = 1.0e-14 * math.exp(-22.51 * tref)
    return {
        "KH2O2": kh2o2, "Ks1": ks1, "FHCH2O2": fhch2o2, "HCSO2": hcso2,
        "XH2O2g": xh2o2g, "XSO2g": xso2g, "XSO2aq": xso2aq,
        "XHSO3": xhso3, "XSO3": xso3, "FHCSO2": fhcso2, "KO0": ko0,
        "KO1": ko1, "KO2": ko2, "HCO3": hco3, "XO3g": xo3g,
        "metcat": metcat, "KHCHO1": khcho1, "KHCHO2": khcho2,
        "KHMS": khms, "KHMS2": 2.65e8 * math.exp(-5.03 * tref),
        "Kw1": kw1, "Hinv": hinv, "HCHCHO": hchcho, "XCH2Og": xhchog,
        "P": p, "LWC": lwc, "RT": rt, "FC": fc, "CNVFAC": cnv,
    }


def eval_k_cld(index, st):
    """Row constant from the tick-resolved parameters (the symbolic_rate
    product assembly over _KCL_ROW_PARAMS + mass action)."""
    ch = _chain(st)
    if ch is None:
        return 0.0
    if index == 1:
        k = (ch["KH2O2"] * ch["Ks1"] * ch["FHCH2O2"] * ch["HCSO2"]
             * ch["XH2O2g"] * ch["XSO2g"] * ch["P"] * ch["LWC"]
             * ch["RT"] * ch["FC"] * ch["CNVFAC"])
    elif index == 2:
        k = ((ch["KO0"] * ch["XSO2aq"] + ch["KO1"] * ch["XHSO3"]
              + ch["KO2"] * ch["XSO3"]) * ch["FHCSO2"] * ch["XSO2g"]
             * ch["P"] * ch["HCO3"] * ch["XO3g"] * ch["LWC"] * ch["RT"]
             * ch["FC"] * ch["CNVFAC"])
    elif index == 3:
        k = (ch["FHCSO2"] * ch["XSO2g"] * ch["metcat"] * ch["LWC"]
             * ch["RT"] * ch["FC"])
    elif index == 4:
        k = ((ch["KHCHO1"] * ch["XHSO3"] + ch["KHCHO2"] * ch["XSO3"])
             * ch["FHCSO2"] * ch["XSO2g"] * ch["P"] * ch["HCHCHO"]
             * ch["XCH2Og"] * ch["LWC"] * ch["RT"] * ch["FC"]
             * ch["CNVFAC"])
    elif index == 5:
        k = ch["KHMS"] * ch["Kw1"] * ch["Hinv"] * 0.7 * ch["FC"]
    elif index == 6:
        # k6 carries its own ÷[SO2] knob (k_{j}_so2inv): the entry gate
        # guarantees SO2 > MINDAT·NUMDEN, and the knob itself refreshes
        # to 0 on gate-off — never 0·Inf
        k = (ch["KHMS2"] * DOH * 0.7 * ch["FC"]
             * (1.0 / st["C"]["SO2"] if _chain(st) is not None else 0.0))
    else:
        raise ValueError(index)
    return k


# ══════════════════════════════════════════════════════════════════════
# Sampled states — mirror the Julia suite's KCLD_ST 1:1
# ══════════════════════════════════════════════════════════════════════

def _base_state():
    # in-cloud box: LWC 0.3 g/m³ (grid LWC/FC with FC 0.2), cloud pH 4,
    # trace transition metals, 0.33 ppb SO2
    return {
        "T": 288.0, "NUMDEN": 2.5e19, "CldFr": 0.2,
        "LWC": 3.0e-7, "P_atm": 1.0,
        "MnII": 1.0e-6, "FeIII": 5.0e-6, "phCloud": 1.0e-4,
        "C": {"SO2": 8.0e9},
    }


STATES = {
    "incld_base": _base_state(),
    "acid": {**_base_state(), "phCloud": 1.0e-3},
    "alkaline": {**_base_state(), "phCloud": 1.0e-6},
    "cold_cloud": {**_base_state(), "T": 262.0, "LWC": 1.0e-6,
                   "NUMDEN": 2.7e19},
    "metals_rich": {**_base_state(), "MnII": 1.0e-5, "FeIII": 2.0e-5},
    "high_alt": {**_base_state(), "P_atm": 0.7, "NUMDEN": 1.9e19},
    # gate edges — each failing condition alone takes the family off
    "gate_fc_off": {**_base_state(), "CldFr": 1.0e-5},
    "gate_T_off": {**_base_state(), "T": 250.0},
    "gate_lwc_off": {**_base_state(), "LWC": 1.0e-21},   # ZP default = 0
    "gate_h_off": {**_base_state(), "phCloud": 0.0},
    "gate_so2_off": {**_base_state(), "C": {"SO2": 0.1}},
}

# the six fullchem equations (native orders 2/2/1/2/1/3 — no strips)
EQUATIONS = {
    1: ("SO2 + H2O2 => SO4", 2),
    2: ("SO2 + O3 => SO4", 2),
    3: ("SO2 => SO4", 1),
    4: ("CH2O + SO2 => HMS", 2),
    5: ("HMS => SO2 + CH2O", 1),
    6: ("HMS + OH + SO2 => 2 SO4 + CH2O + 2 PSO4AQ", 3),
}


# ══════════════════════════════════════════════════════════════════════
# Tests
# ══════════════════════════════════════════════════════════════════════

class TestRegistryShape:
    @pytest.mark.parametrize("index", list(range(1, 7)),
                             ids=[f"K_CLD({i})" for i in range(1, 7)])
    def test_flat_index_schema(self, index):
        """The converter carries NO physics: flat gc-het-aqueous + index —
        the runtime transcribes AQCHEM_SO2 wholesale (unlike the
        het-params families)."""
        r = lookup_function("K_CLD", [float(index)])
        assert isinstance(r, dict)   # narrow the dict | list[dict] union
        assert r["cantera_type"] == "custom-rate"
        assert r["class"] == "gc-het-aqueous"
        assert r["index"] == index
        assert set(r) == {"cantera_type", "class", "index"}

    def test_equations_and_orders(self):
        """The 6 K_CLD rows of fullchem.eqn (all native — no strips, no
        prescribed educts; SO2/H2O2/O3/CH2O/HMS/OH are gas tracers)."""
        for eq, order in EQUATIONS.values():
            lhs = eq.split("=>")[0]
            assert order == sum(1 for _ in lhs.replace("+", " ").split())


class TestRecomputeVsFortran:
    """Schema evaluator == Fortran transcription at every sampled state."""

    @pytest.mark.parametrize("index", list(range(1, 7)),
                             ids=[f"K_CLD({i})" for i in range(1, 7)])
    @pytest.mark.parametrize("state_name", list(STATES))
    def test_row_constant_matches_fortran(self, index, state_name):
        st = STATES[state_name]
        got = eval_k_cld(index, st)
        want = ref_k_cld(index, st)
        # abs=0.0: the default abs=1e-12 hole makes sub-1e-12 row constants
        # (gate-folded zeros, the cold low-LWC rows) vacuously equal
        assert got == pytest.approx(want, rel=1e-12, abs=0.0)


class TestGateAndPins:
    def test_gate_off_is_exactly_zero(self):
        """Every gate state: the WHOLE family folds exact structural zero
        (chain None → all params 0), including row 6's ÷[SO2] knob —
        never a division by a raw input."""
        for sname in ("gate_fc_off", "gate_T_off", "gate_lwc_off",
                      "gate_h_off", "gate_so2_off"):
            st = STATES[sname]
            for i in range(1, 7):
                assert eval_k_cld(i, st) == 0.0
                assert ref_k_cld(i, st) == 0.0

    def test_so2_vv_floor(self):
        """MINDAT·NUMDEN = 1e-20 · 2.5e19 = 0.25 molec/cm³: 0.3 on, 0.2 off."""
        on = {**_base_state(), "C": {"SO2": 0.3}}
        off = {**_base_state(), "C": {"SO2": 0.2}}
        assert eval_k_cld(1, on) > 0.0
        assert eval_k_cld(1, off) == 0.0

    def test_row6_flux_so2_independent(self):
        """The ÷[SO2] compensation (SDE 2023-10-21): k6·[SO2] — the FLUX
        coefficient per [SO2] — is [SO2]-independent while SO2 stays in
        the equation."""
        lo = {**_base_state(), "C": {"SO2": 1.0e10}}
        hi = {**_base_state(), "C": {"SO2": 1.0e11}}
        assert (eval_k_cld(6, lo) * 1.0e10
                == pytest.approx(eval_k_cld(6, hi) * 1.0e11,
                                 rel=1e-12, abs=0.0))

    def test_row5_scales_inverse_h(self):
        """HMS + OH⁻: at fixed T the row constant is exactly ∝ 1/H⁺."""
        h_ref = _base_state()["phCloud"]
        h_acid = 10.0 * h_ref
        k_ref = eval_k_cld(5, _base_state())
        k_acid = eval_k_cld(5, {**_base_state(), "phCloud": h_acid})
        assert k_acid * 10.0 == pytest.approx(k_ref, rel=1e-12, abs=0.0)

    def test_o3_channel_ph_switch(self):
        """Hoffmann pH switch: between pH 4 and 6 the O3 channel's dominant
        S(IV) species flips HSO3⁻ → SO3²⁻ (KO2·XSO3 overtakes KO1·XHSO3) —
        the family's whole point (pH is the core variable)."""
        k_acid = eval_k_cld(2, STATES["acid"])
        k_alk = eval_k_cld(2, STATES["alkaline"])
        assert k_alk > 100.0 * k_acid

    def test_siv_speciation_sums_to_one(self):
        """The three ionization fractions share one denominator — a
        transcription typo in any breaks the identity."""
        for sname, st in STATES.items():
            if sname.startswith("gate_"):
                continue
            h, tref = st["phCloud"], 298.15 / st["T"] - 1.0
            ks1 = 1.30e-2 * math.exp(6.75 * tref)
            ks2 = 6.31e-8 * math.exp(5.05 * tref)
            a0 = 1.0 / (1.0 + ks1 / h + ks1 * ks2 / (h * h))
            a1 = 1.0 / (1.0 + h / ks1 + ks2 / h)
            a2 = 1.0 / (1.0 + h / ks2 + h * h / (ks1 * ks2))
            assert a0 + a1 + a2 == pytest.approx(1.0, rel=1e-12, abs=0.0)
