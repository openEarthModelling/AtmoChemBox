"""Cross-language parity tests for the two 14.8.0 het families.

gc-het-so2-mp (HMSDecomp/HMSOxidation, Travis2025) and gc-het-cloud-mdl
(K_MDL, Yang2025).  Like gc-het-aqueous the converter emits NO physics —
flat ``class`` + ``function``/``kparam`` keys ride as top-level reaction
entries (heterogeneous.py ``_extract_so2_mp``/``_extract_k_mdl``); this file
pins where the numbers come from and how the Julia runtime (GEOS_Chem_Het)
must fold them:

  1. gc-het-so2-mp — pure scenario-param passthrough.  Upstream derives
     H%KaqHMS/KaqHMS2 in fullChem_SetStateHet (fullchem_HetStateFuncs.F90
     :717-731) from the AEROSOL pH chain — NOT the 0.7-cloud-scavenged
     AQCHEM_SO2 values that feed K_CLD(5)/(6) (the two derivations share
     only the KHMS/KHMS2 Arrhenius cores).  The runtime resolves
     ``k_{j}`` = scenario.KaqHMS / KaqHMS2 per refresh tick (default-0
     HetScenario → structural zero) and folds ODE_X^(order-1) in
     symbolic_rate: HMSDecomp is order 1 (no fold), HMSOxidation order 3
     (×ODE_X² — CGS cm⁶/molec²/s k on a mol/m³ ODE).
  2. gc-het-cloud-mdl — the one BARE-name het rate (``CH2O = MDL :
     K_MDL;``, no call parens).  Closed form Cloud_CH2O_MDL
     (fullchem_SulfurChemFuncs.F90 :3793-3857, Nguyen et al. 2023 S21/S24/S25)
     transcribed twice: the Fortran named-variable flow vs the runtime's
     tick-resolved plan (state [MDL]/[CH2O] + scenario CldFr/LWC/T).

Both sides return the ROW CONSTANT (the coefficient the equation's mass
action multiplies).  abs=0.0 throughout — the default abs=1e-12 hole makes
sub-1e-12 comparisons vacuously true (the P2 audit lesson).

Note (fix ①, 2026-11-04): ``eval_k_mdl`` below stays the PURE closed form —
the SET_SO2 entry-gate coupling (fullchem_SulfurChemFuncs.F90 :1078-1085;
gate-off ⇒ ``K_MDL = 0`` structurally, entry zeroing :1033) lives in the
Julia refresh layer (``_set_so2_open``, GEOS_Chem_State state/aq_chain.jl — the same
predicate ``_kcl_chain`` tests), NOT in the Python contract.  See
docs/het_parity_closeout_design.md §3.
"""

import math

import pytest

ODE_X = 6.02214076e17   # molec/cm³ per mol/m³ — the ChemMechSim ODE fold

# The three fullchem.eqn 14.8.0 rows, verbatim (:506, :1814-1815)
EQUATIONS = {
    "HMSDecomp": ("HMS => SO2 + CH2O + LHMSMP", 1),
    "HMSOxidation": ("HMS + OH + SO2 => 2 SO4 + CH2O + 2 PSO4MP", 3),
    "K_MDL": ("CH2O => MDL", 1),
}


# ══════════════════════════════════════════════════════════════════════
# Fortran references
# ══════════════════════════════════════════════════════════════════════

def _tref(t):
    return 298.15 / t - 1.0


def ref_kaq_hms(st):
    """H%KaqHMS [1/s] — fullChem_SetStateHet :717-721.

    KHMS·(Kw1/Hplus_a) with NO 0.7 cloud-scavenging factor (aerosol
    multiphase channel) and the AEROSOL H⁺ (pH_a), not cloud Hplus.
    """
    kw1 = 1.0e-14 * math.exp(-22.51 * _tref(st["T"]))
    khms = 3.6e3 * math.exp(-15.09 * _tref(st["T"]))
    return khms * (kw1 / st["Hplus_a"])


def ref_kaq_hms2(st):
    """H%KaqHMS2 [cm3/molec/s] — fullChem_SetStateHet :725-731.

    KHMS2·dOH with dOH = hydroxide/RHO_num carried as a direct scenario
    input; again NO 0.7 (contrast AQCHEM_SO2 :3570).
    """
    khms2 = 2.65e8 * math.exp(-5.03 * _tref(st["T"]))
    return khms2 * st["dOH"]


def ref_kaq_hms_cloud(st):
    """The CLOUD-channel derivation that feeds K_CLD(5) (AQCHEM_SO2 :3566)
    — same Arrhenius cores but 0.7-scavenged and cloud-H⁺.  Pinned here
    only to prove the two channels are NOT interchangeable."""
    kw1 = 1.0e-14 * math.exp(-22.51 * _tref(st["T"]))
    khms = 3.6e3 * math.exp(-15.09 * _tref(st["T"]))
    return khms * (kw1 / st["Hplus"]) * 0.7


def _safe_div(num, denom):
    """SafeDiv(num, denom, 0.0) — Fortran rateLawUtilFuncs."""
    return num / denom if denom != 0.0 else 0.0


def ref_k_mdl(st):
    """Cloud_CH2O_MDL — straight-line Fortran flow (:3826-3856).

    Y_MDL (Nguyen et al. 2023 S21) if LWC > 0 else 0; ratio from gas
    state; Y' = max(0, Y − (1−Y)·ratio) (S24); K = Y'·(FC/3600) (S25).
    """
    fc, tk, lwc = st["CldFr"], st["T"], st["LWC"]
    y_mdl = 0.0
    if lwc > 0.0:
        y_num = ((1.0 - fc) * 0.664
                 + 1.0 / (1.38e-5 * math.exp(6242.0 / tk) * tk * lwc))
        y_denom = (1.0 + (1.0 + 0.0391 * math.exp(-208.0 / tk))
                   / (5.39e-7 * math.exp(6034.0 / tk) * tk * lwc))
        y_mdl = _safe_div(y_num, y_denom)
    mdl_0 = st["C"]["MDL"]
    ch2o_0 = st["C"]["CH2O"] + st["C"]["MDL"]
    ratio = _safe_div(mdl_0, ch2o_0)
    yprime = max(0.0, y_mdl - (1.0 - y_mdl) * ratio)
    return yprime * (fc / 3600.0)


# ══════════════════════════════════════════════════════════════════════
# Schema evaluators — the Julia runtime contracts
# ══════════════════════════════════════════════════════════════════════

def eval_hms(name, st):
    """GEOS_Chem_So2MP row constant: the tick-resolved scenario param, passed
    through verbatim (no T dependence inside the law — default-0
    HetScenario keeps the row structurally zero until a scenario sets
    it)."""
    return st.get({"HMSDecomp": "KaqHMS", "HMSOxidation": "KaqHMS2"}[name], 0.0)


def eval_k_mdl(st):
    """GEOS_Chem_CloudMDL row constant: the per-tick closed form over state
    [MDL]/[CH2O] and scenario CldFr/LWC/T — grouped as the refresh plan
    resolves it (yield first, then the state-dependent clamp), not the
    Fortran named-variable flow."""
    fc, tk, lwc = st["CldFr"], st["T"], st["LWC"]
    if lwc > 0.0:
        henry = 1.38e-5 * math.exp(6242.0 / tk) * tk * lwc
        sulf = 5.39e-7 * math.exp(6034.0 / tk) * tk * lwc
        y = ((1.0 - fc) * 0.664 + 1.0 / henry) / (1.0
             + (1.0 + 0.0391 * math.exp(-208.0 / tk)) / sulf)
    else:
        y = 0.0
    mdl, ch2o = st["C"]["MDL"], st["C"]["CH2O"]
    ratio = mdl / (ch2o + mdl) if (ch2o + mdl) != 0.0 else 0.0
    return max(0.0, y - (1.0 - y) * ratio) * (fc / 3600.0)


# ══════════════════════════════════════════════════════════════════════
# Sampled states
# ══════════════════════════════════════════════════════════════════════

def _so2_state():
    # aerosol pH 4, a plausible SetHetState dOH magnitude
    return {"T": 288.0, "Hplus_a": 1.0e-4, "dOH": 1.0e-13, "Hplus": 1.0e-4}


SO2_STATES = {
    "base": _so2_state(),
    "acid_aerosol": {**_so2_state(), "Hplus_a": 1.0e-3, "Hplus": 1.0e-3},
    "alkaline_aerosol": {**_so2_state(), "Hplus_a": 1.0e-6, "Hplus": 1.0e-6},
    "warm": {**_so2_state(), "T": 298.0},
    "cold": {**_so2_state(), "T": 262.0},
    "oh_rich": {**_so2_state(), "dOH": 1.0e-12},
}


def _mdl_state():
    # mirror the K_CLD suite's in-cloud box (LWC 0.3 g/m3, FC 0.2); MDL
    # trace vs CH2O so the S24 clamp stays OPEN at base (Y~0.046 — the
    # clamp shuts once MDL/CH2O grows past ~Y/(1-Y), see ratio_clamp)
    return {"T": 288.0, "CldFr": 0.2, "LWC": 3.0e-7,
            "C": {"MDL": 2.0e7, "CH2O": 1.0e9}}


MDL_STATES = {
    "incld_base": _mdl_state(),
    "warm_cloud": {**_mdl_state(), "T": 298.0},
    "cold_cloud": {**_mdl_state(), "T": 262.0},
    "overcast": {**_mdl_state(), "CldFr": 0.8},
    "thin_cloud": {**_mdl_state(), "LWC": 1.0e-9},
    "dense_cloud": {**_mdl_state(), "LWC": 3.0e-6},
    "mdl_zero": {**_mdl_state(), "C": {"MDL": 0.0, "CH2O": 1.0e9}},
    # gate/edge states — each takes the row to an exact structural zero
    "gate_lwc_zero": {**_mdl_state(), "LWC": 0.0},     # ZP default
    "gate_fc_zero": {**_mdl_state(), "CldFr": 0.0},
    "ratio_clamp": {**_mdl_state(), "C": {"MDL": 1.0e12, "CH2O": 1.0e6}},
    "both_zero": {**_mdl_state(), "C": {"MDL": 0.0, "CH2O": 0.0}},
}


# ══════════════════════════════════════════════════════════════════════
# gc-het-so2-mp
# ══════════════════════════════════════════════════════════════════════

class TestSo2MpPassthrough:
    def test_row_constant_is_scenario_param(self):
        """The law adds nothing: k_j == the scenario param verbatim."""
        st = {**_so2_state(), "KaqHMS": 3.3e-7, "KaqHMS2": 5.1e-5}
        assert eval_hms("HMSDecomp", st) == 3.3e-7
        assert eval_hms("HMSOxidation", st) == 5.1e-5

    def test_default_scenario_is_structural_zero(self):
        """No scenario → params absent → the RHS folds exact zero (the
        zero-perturbation contract shared with the other families)."""
        for name in ("HMSDecomp", "HMSOxidation"):
            assert eval_hms(name, _so2_state()) == 0.0


class TestSo2MpDerivation:
    """The SetHetState derivation the scenario-Function API must
    reproduce (constants pinned; the aerosol chain itself — Henry,
    S(IV) speciation, reacto-diffusion — stays upstream)."""

    @pytest.mark.parametrize("state_name", list(SO2_STATES))
    def test_kaq_hms_magnitude_is_physical(self, state_name):
        # 1e-10..1e-5 s-1 across the sampled aerosol-pH/T range
        k = ref_kaq_hms(SO2_STATES[state_name])
        assert 1.0e-10 < k < 1.0e-5

    def test_kaq_hms_scales_inverse_hplus(self):
        """HMS + OH-: at fixed T exactly ∝ 1/H⁺ (both channels share
        this — the pin is the Kw1 numerator)."""
        lo, hi = _so2_state(), {**_so2_state(), "Hplus_a": 1.0e-3}
        assert ref_kaq_hms(hi) * 10.0 == pytest.approx(
            ref_kaq_hms(lo), rel=1e-12, abs=0.0)

    def test_kaq_hms2_scales_with_doh(self):
        lo, hi = _so2_state(), {**_so2_state(), "dOH": 1.0e-12}
        assert ref_kaq_hms2(hi) == pytest.approx(
            10.0 * ref_kaq_hms2(lo), rel=1e-12, abs=0.0)

    def test_aerosol_channel_has_no_cloud_scavenging(self):
        """The trap this family exists to avoid: K_CLD(5) divides the
        SAME KHMS·(Kw1/H⁺) core by nothing extra while the AQCHEM_SO2
        cloud KaqHMS carries ×0.7 — at equal H⁺ the aerosol H%KaqHMS is
        exactly 1/0.7 of the cloud value."""
        st = _so2_state()
        assert ref_kaq_hms(st) == pytest.approx(
            ref_kaq_hms_cloud(st) / 0.7, rel=1e-12, abs=0.0)

    def test_kaq_hms_reference_values(self):
        """Spot pins at T=288: KHMS = 2.1151e3 L/mol/s,
        Kw1 = 4.5234e-15 — the shared Arrhenius cores."""
        assert 3.6e3 * math.exp(-15.09 * _tref(288.0)) == pytest.approx(
            2.1151e3, rel=1e-4, abs=0.0)
        assert 1.0e-14 * math.exp(-22.51 * _tref(288.0)) == pytest.approx(
            4.5234e-15, rel=1e-4, abs=0.0)


# ══════════════════════════════════════════════════════════════════════
# gc-het-cloud-mdl
# ══════════════════════════════════════════════════════════════════════

class TestKMdlRecompute:
    """Tick plan == Fortran transcription at every sampled state."""

    @pytest.mark.parametrize("state_name", list(MDL_STATES))
    def test_row_constant_matches_fortran(self, state_name):
        st = MDL_STATES[state_name]
        got = eval_k_mdl(st)
        want = ref_k_mdl(st)
        assert got == pytest.approx(want, rel=1e-12, abs=0.0)

    def test_base_magnitude_is_physical(self):
        # ~1e-6..1e-4 1/s in a partly cloudy cell — hour-scale conversion
        k = eval_k_mdl(_mdl_state())
        assert 1.0e-6 < k < 1.0e-4


class TestKMdlGatesAndPins:
    def test_lwc_zero_is_exactly_zero(self):
        """The Fortran guard: Y=0 when LWC=0, then Y' = max(0, −ratio)
        = 0 — structural zero, never a division by LWC."""
        assert eval_k_mdl(MDL_STATES["gate_lwc_zero"]) == 0.0
        assert ref_k_mdl(MDL_STATES["gate_lwc_zero"]) == 0.0

    def test_fc_zero_is_exactly_zero(self):
        """S25 multiplies by FC/TAUC: clear-sky fraction 0 → K=0."""
        assert eval_k_mdl(MDL_STATES["gate_fc_zero"]) == 0.0
        assert ref_k_mdl(MDL_STATES["gate_fc_zero"]) == 0.0

    def test_ratio_clamp_is_exactly_zero(self):
        """S24's max(0, ·): abundant MDL vs trace CH2O drives the
        argument negative — clamped to exactly 0, not a small negative."""
        assert eval_k_mdl(MDL_STATES["ratio_clamp"]) == 0.0
        assert ref_k_mdl(MDL_STATES["ratio_clamp"]) == 0.0

    def test_mdl_zero_is_pure_yield(self):
        """ratio=0 → Y' = Y: K = Y_MDL·FC/3600, independent of [CH2O]."""
        st = MDL_STATES["mdl_zero"]
        assert eval_k_mdl(st) == pytest.approx(
            ref_k_mdl(st), rel=1e-12, abs=0.0)
        ch2o_rich = {**st, "C": {"MDL": 0.0, "CH2O": 1.0e11}}
        assert eval_k_mdl(ch2o_rich) == pytest.approx(
            eval_k_mdl(st), rel=1e-12, abs=0.0)

    def test_both_zero_safediv_semantics(self):
        """MDL=CH2O=0: SafeDiv(0, 0, 0) = 0 → ratio 0 → K = Y·FC/3600 —
        the Fortran produces yield from an empty cell; pin the 0/0 → 0
        (a plain Python `/` would raise)."""
        st = MDL_STATES["both_zero"]
        assert eval_k_mdl(st) == ref_k_mdl(st) > 0.0

    def test_yield_bounds(self):
        """Y_MDL is a fraction: 0 <= Y < 1 for every LWC > 0 state."""
        for st in MDL_STATES.values():
            if st["LWC"] <= 0.0:
                continue
            fc, tk, lwc = st["CldFr"], st["T"], st["LWC"]
            y_num = ((1.0 - fc) * 0.664
                     + 1.0 / (1.38e-5 * math.exp(6242.0 / tk) * tk * lwc))
            y_denom = (1.0 + (1.0 + 0.0391 * math.exp(-208.0 / tk))
                       / (5.39e-7 * math.exp(6034.0 / tk) * tk * lwc))
            y = y_num / y_denom
            assert 0.0 <= y < 1.0

    def test_k_scales_with_cloud_fraction_yield_side(self):
        """FC enters twice (yield + final multiply) — not a plain ∝FC.
        Pin the exact ratio at two cloud fractions against the Fortran."""
        k_lo = ref_k_mdl(_mdl_state())
        k_hi = ref_k_mdl({**_mdl_state(), "CldFr": 0.4})
        assert k_hi != pytest.approx(2.0 * k_lo, rel=1e-6, abs=0.0)
        assert eval_k_mdl({**_mdl_state(), "CldFr": 0.4}) == pytest.approx(
            k_hi, rel=1e-12, abs=0.0)


# ══════════════════════════════════════════════════════════════════════
# Equations and the ODE unit fold
# ══════════════════════════════════════════════════════════════════════

class TestEquationsAndUnitFold:
    """The P3 ★audit lesson: ChemMechSim lowers the ODE in mol/m³, so a
    CGS k multiplying an order-N mass action MUST carry ODE_X^(N-1) —
    the fold lives in symbolic_rate, and only the order-1 rows are
    exempt (k_CGS ≡ k_SI)."""

    @pytest.mark.parametrize("name", list(EQUATIONS))
    def test_equation_order(self, name):
        """Orders pinned from fullchem.eqn: 1 / 3 / 1 — the LHS token
        count is the mass-action order the fold exponent follows."""
        eq, order = EQUATIONS[name]
        lhs = eq.split("=>")[0]
        assert order == sum(
            int(tok) if tok.isdigit() else 1
            for tok in lhs.replace("+", " ").split())

    def test_fold_exponent_by_row(self):
        """HMSDecomp/K_MDL: ×1 (order 1). HMSOxidation: ×ODE_X² (order 3)
        — the cm⁶/molec²/s KaqHMS2 on a mol/m³ ODE."""
        folds = {"HMSDecomp": 1.0, "HMSOxidation": ODE_X ** 2,
                 "K_MDL": 1.0}
        for name, (_, order) in EQUATIONS.items():
            assert folds[name] == ODE_X ** (order - 1)
