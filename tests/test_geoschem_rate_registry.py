"""Tests for the GEOS-Chem gas-phase rate registry.

Covers the 32 registered functions (``parsers/rate_registry/geoschem.py`` +
the ``GCARR_*`` templates in ``base.py``) and the consolidated 6-class custom
taxonomy:

    gc-troe-branch (95 rxns)  gc-jpl (13)   gc-rational-M (14)
    gc-arr-mobius (10)        gc-ho2ho2 (1) gc-tunneling-plus (2)

plus ``GC_RO2HO2_aca`` folded to native Arrhenius.

Expected values are recomputed independently from the Fortran bodies in
``origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90`` at sampled (T, M)
states (the ``test_wrf_rate_registry.py`` style).  The evaluators below
implement the schema documented in ``parsers/rate_registry/CLAUDE.md``
("Consolidated custom-rate schema") — the same contract ``julia_runner/src/GEOS_Chem/GEOS_Chem_Gas.jl``
implements at runtime.  Units: CGS (cm, molec, s),
Ea in Kelvin (KPP R = 1).
"""

import math

import pytest
from ruamel.yaml import YAML

from kpp_cantera_converter.parsers.rate_registry import (
    GCRateFunction,
    REGISTRY,
    lookup_function,
)

# Sampled states (K, molec/cm3) spanning the troposphere/stratosphere.
T_GRID = (200.0, 240.0, 273.15, 298.15, 300.0, 320.0)
M_GRID = (5e17, 5e18, 2.46e19, 8e19)
STATES = [(T, M) for T in T_GRID for M in M_GRID]


# ── Complete registry ─────────────────────────────────────────────────

EXPECTED_FUNCTIONS = [
    # Native Arrhenius templates (base.py)
    "GCARR_ac", "GCARR_ab", "GCARR_abc",
    # gc-troe-branch, plain mode (ex Cantera simplified-Troe falloff)
    "GCJPLPR_aa", "GCJPLPR_aba", "GCJPLPR_abab", "GCJPLPR_abcabc",
    "GC_PAN_abab", "GC_PAN_acac",
    # gc-troe-branch, branch mode
    "GC_NIT", "GC_ALK", "GC_RO2NO_A2_aca", "GC_RO2NO_B2_aca",
    # gc-jpl
    "GCJPLEQ_acabab", "GCJPLAC_ababac",
    # gc-rational-M
    "GC_EPO_a", "GC_GLYXNO3_ac", "GC_DMSOH_acac",
    # gc-arr-mobius
    "GC_ISO1", "GC_ISO2", "GC_TBRANCH_1_acac",
    "GC_GLYCOH_A_a", "GC_GLYCOH_B_a", "GC_HACOH_A_ac", "GC_HACOH_B_ac",
    # gc-ho2ho2 / gc-tunneling-plus (frozen schemas)
    "GC_HO2HO2_acac", "TUNPLUS_abcde",
    # Native Arrhenius (folded / promoted)
    "GC_RO2HO2_aca", "GC_RO2NO_A1_ac", "GC_RO2NO_B1_ac",
    "ARRPLUS_ade", "ARRPLUS_abde",
    # carbon mechanism host slots (HEMCO-supplied array elements, not
    # chemistry — see origin_mechanisms/geoschem_14.8.0/NOTES.md)
    "K_TROP", "K_STRAT",
]

CLASS_OF = {
    "GCJPLPR_aa": "gc-troe-branch", "GCJPLPR_aba": "gc-troe-branch",
    "GCJPLPR_abab": "gc-troe-branch", "GCJPLPR_abcabc": "gc-troe-branch",
    "GC_PAN_abab": "gc-troe-branch", "GC_PAN_acac": "gc-troe-branch",
    "GC_NIT": "gc-troe-branch", "GC_ALK": "gc-troe-branch",
    "GC_RO2NO_A2_aca": "gc-troe-branch", "GC_RO2NO_B2_aca": "gc-troe-branch",
    "GCJPLEQ_acabab": "gc-jpl", "GCJPLAC_ababac": "gc-jpl",
    "GC_EPO_a": "gc-rational-M", "GC_GLYXNO3_ac": "gc-rational-M",
    "GC_DMSOH_acac": "gc-rational-M",
    "GC_ISO1": "gc-arr-mobius", "GC_ISO2": "gc-arr-mobius",
    "GC_TBRANCH_1_acac": "gc-arr-mobius",
    "GC_GLYCOH_A_a": "gc-arr-mobius", "GC_GLYCOH_B_a": "gc-arr-mobius",
    "GC_HACOH_A_ac": "gc-arr-mobius", "GC_HACOH_B_ac": "gc-arr-mobius",
    "GC_HO2HO2_acac": "gc-ho2ho2", "TUNPLUS_abcde": "gc-tunneling-plus",
}


class TestRegistryCompleteness:
    def test_registry_has_all_34_gas_functions(self):
        assert len(EXPECTED_FUNCTIONS) == 34
        for name in EXPECTED_FUNCTIONS:
            assert name in REGISTRY, f"{name} missing from REGISTRY"

    def test_all_entries_are_gcratefunction(self):
        for name, entry in REGISTRY.items():
            assert isinstance(entry, GCRateFunction), f"{name} is not a GCRateFunction"

    def test_cantera_type_by_class(self):
        native = ["GCARR_ac", "GCARR_ab", "GCARR_abc", "GC_RO2HO2_aca",
                  "GC_RO2NO_A1_ac", "GC_RO2NO_B1_ac",
                  "ARRPLUS_ade", "ARRPLUS_abde"]
        for name in native:
            assert REGISTRY[name].cantera_type == "arrhenius", name
        for name, cls in CLASS_OF.items():
            assert REGISTRY[name].cantera_type == "custom-rate", name
            out = REGISTRY[name].extract_params([0.5] * len(REGISTRY[name].arg_names))
            if isinstance(out, list):
                out = out[0]
            assert out["class"] == cls, f"{name} -> {out.get('class')} != {cls}"

    def test_custom_classes_are_exactly_six(self):
        classes = set(CLASS_OF.values())
        assert classes == {"gc-troe-branch", "gc-jpl", "gc-rational-M",
                           "gc-arr-mobius", "gc-ho2ho2", "gc-tunneling-plus"}


class TestHostRateSlots:
    """K_TROP/K_STRAT (carbon mechanism): HEMCO-supplied array elements used
    as KPP rate expressions. Pure host-slot placeholders — no physics to
    recompute; the runtime resolves the slot value from the scenario
    (default 0 → structural zero), isomorphic to WRF's wrf-photolysis
    J-channel placeholders."""

    def test_slot_schema(self):
        for i in (1, 2, 3):
            out = lookup_function("K_TROP", [float(i)])
            assert out == {"cantera_type": "custom-rate",
                           "class": "geoschem-host-rate",
                           "slot": f"k_Trop({i})"}
            out = lookup_function("K_STRAT", [float(i)])
            assert out == {"cantera_type": "custom-rate",
                           "class": "geoschem-host-rate",
                           "slot": f"k_Strat({i})"}

    def test_case_insensitive_lookup(self):
        # carbon.eqn spells the calls lowercase-first: k_Trop(1), k_Strat(3)
        out = lookup_function("k_Trop", [1.0])
        assert out["slot"] == "k_Trop(1)"
        out = lookup_function("k_Strat", [3.0])
        assert out["slot"] == "k_Strat(3)"

    def test_registry_entries(self):
        for name in ("K_TROP", "K_STRAT"):
            entry = REGISTRY[name]
            assert entry.cantera_type == "custom-rate"
            assert entry.arg_names == ["index"]


# ── Schema evaluators (the CLAUDE.md contract, re-implemented here) ───

def arr_limit(p, T, prefix):
    """Arrhenius limit k(T) = A*(T/Tref)^b*exp(-Ea/T), Tref = 300 default."""
    tref = p.get(prefix + "-Tref", 300.0)
    return (p[prefix + "-A"] * (T / tref) ** p[prefix + "-b"]
            * math.exp(-p[prefix + "-Ea"] / T))


def troe1(p, T, M):
    """Troe1 core: high*Pr/(1+Pr)*Fc^(1/(1+(log10(Pr)/N)^2)), Pr = low*[M]/high."""
    low = arr_limit(p, T, "low") * M
    high = arr_limit(p, T, "high")
    pr = low / high
    return high * (pr / (1.0 + pr)) * p["Fc"] ** (
        1.0 / (1.0 + (math.log10(pr) / p["N"]) ** 2))


def gc_troe_branch_k(p, T, M):
    if p["mode"] == "plain":
        return troe1(p, T, M)
    K = troe1(p, T, M)
    S = K if p["branch"] == "K" else p["D"]
    karr = (p["arr-A"] * (p.get("arr-x0", 1.0) - T * p.get("arr-y0", 0.0))
            * math.exp(p["arr-c"] / T))
    k = karr * S / (K + p["D"])
    if p.get("clamp") == "max0":
        k = max(k, 0.0)
    return k


def gc_jpl_k(p, T, M):
    ktroe = troe1(p, T, M)
    if p["mode"] == "eq":
        return ktroe / (p["back-A"] * math.exp(p["back-c"] / T))
    # ac mode: activation path competing with the termolecular association
    return (p["act-A"] * math.exp(p["act-c"] / T)
            * (1.0 - ktroe / arr_limit(p, T, "high")))


def gc_rational_M_k(p, T, M):
    def slot(base, exps):
        return sum(c * math.exp(e / T)
                   for c, e in zip(p.get(base, []), p.get(exps, [])))
    num = slot("num0", "num0c") + M * slot("num1", "num1c")
    den = slot("den0", "den0d") + M * slot("den1", "den1d")
    return num / den


def gc_arr_mobius_k(p, T):
    X = (p["X-A"] * math.exp(p["X-gamma"] * T + p["X-delta"] / T
                             + p["X-eps"] / T ** 3))
    num = p["u0"] + p["u1"] * X
    if p.get("clamp-num") == "max0":
        num = max(num, 0.0)
    elif p.get("clamp-num") == "min1":
        num = min(num, 1.0)
    return p["A"] * math.exp(p["c"] / T) * num / (p["v0"] + p["v1"] * X)


def gc_ho2ho2_k(p, T, M, h2o):
    return ((p["a0"] * math.exp(p["c0"] / T)
             + p["a1"] * math.exp(p["c1"] / T) * M)
            * (1.0 + 1.4e-21 * h2o * math.exp(2200.0 / T)))


def gc_tunneling_k(p, T):
    return max(p["a0"] * (p["d0"] + T * p["e0"])
               * math.exp(p["b0"] / T) * math.exp(p["c0"] / T ** 3), 0.0)


def assert_matches_on_grid(got, want, rel=1e-12, states=None):
    """got/want: callables (T, M) -> k. Compare over the sampled grid."""
    for T, M in (states or STATES):
        assert got(T, M) == pytest.approx(want(T, M), rel=rel, abs=0), (T, M)


# ── Native Arrhenius templates ────────────────────────────────────────

class TestGCARRTemplates:
    """k = a*exp(c/T), a*(300/T)^b, a*(300/T)^b*exp(c/T)."""

    def test_gcarr_ac(self):
        out = lookup_function("GCARR_ac", [3.00e-12, -1500.0])
        assert out == {"cantera_type": "arrhenius", "A": 3.00e-12,
                       "b": 0.0, "Ea": 1500.0}

    def test_gcarr_ac_positive_c(self):
        out = lookup_function("GCARR_ac", [1.2e-11, 500.0])
        assert out["Ea"] == -500.0

    def test_gcarr_ab(self):
        out = lookup_function("GCARR_ab", [2.5e-12, 1.5])
        assert out["A"] == pytest.approx(2.5e-12 * 300.0 ** 1.5, abs=0)
        assert out["b"] == -1.5
        assert out["Ea"] == 0.0

    def test_gcarr_abc(self):
        out = lookup_function("GCARR_abc", [1.2e-11, -1.5, -300.0])
        assert out["A"] == pytest.approx(1.2e-11 * 300.0 ** -1.5, abs=0)
        assert out["b"] == 1.5
        assert out["Ea"] == 300.0

    def test_negative_a_propagates(self):
        out = lookup_function("GCARR_ac", [-3.0e-12, -1500.0])
        assert out["A"] == -3.0e-12
        assert "negative-A" not in out  # flagging happens in the transformer


class TestRO2NOPromoted:
    """GC_RO2NO_A1/B1_ac: constant FYRNO3_C1 = 3e-4 yield factors."""

    FYRNO3_C1 = 3.0e-4

    def test_a1_channel(self):
        out = lookup_function("GC_RO2NO_A1_ac", [3.00e-12, -1500.0])
        assert out["cantera_type"] == "arrhenius"
        assert out["A"] == pytest.approx(3.00e-12 * self.FYRNO3_C1, abs=0)
        assert out["b"] == 0.0
        assert out["Ea"] == 1500.0

    def test_b1_channel(self):
        out = lookup_function("GC_RO2NO_B1_ac", [3.00e-12, -1500.0])
        assert out["A"] == pytest.approx(3.00e-12 * (1.0 - self.FYRNO3_C1), abs=0)
        assert out["Ea"] == 1500.0

    def test_channels_sum_to_parent(self):
        a = lookup_function("GC_RO2NO_A1_ac", [2.5e-12, -400.0])
        b = lookup_function("GC_RO2NO_B1_ac", [2.5e-12, -400.0])
        assert a["A"] + b["A"] == pytest.approx(2.5e-12, abs=0)


class TestRO2HO2Folded:
    """GC_RO2HO2_aca folds exactly: the carbon factor is T-independent."""

    ARGS = [2.91e-13, 1300.0, 3.0]  # fullchem.eqn: KO2 + HO2 = RB3P etc.

    def test_native_arrhenius_params(self):
        out = lookup_function("GC_RO2HO2_aca", self.ARGS)
        assert out["cantera_type"] == "arrhenius"
        assert out["A"] == pytest.approx(2.91e-13 * (1.0 - math.exp(-0.245 * 3.0)), abs=0)
        assert out["b"] == 0.0
        assert out["Ea"] == -1300.0

    def test_matches_fortran_on_t_grid(self):
        a0, c0, a1 = self.ARGS
        out = lookup_function("GC_RO2HO2_aca", self.ARGS)

        def k_arr(T, _M):
            return out["A"] * T ** out["b"] * math.exp(-out["Ea"] / T)

        def fortran(T, _M):
            return a0 * math.exp(c0 / T) * (1.0 - math.exp(-0.245 * a1))

        assert_matches_on_grid(k_arr, fortran)


class TestArrplusMultiChannel:
    def test_ade(self):
        out = lookup_function("ARRPLUS_ade", [1.2e-34, 1.8, 0.003])
        assert isinstance(out, list) and len(out) == 2
        assert out[0] == {"cantera_type": "arrhenius", "A": pytest.approx(1.2e-34 * 1.8, abs=0),
                          "b": 0.0, "Ea": 0.0}
        assert out[1]["A"] == pytest.approx(1.2e-34 * 0.003, abs=0)
        assert out[1]["b"] == 1.0

    def test_abde(self):
        out = lookup_function("ARRPLUS_abde", [1.2e-34, 2.0, 1.8, 0.003])
        assert out[0]["Ea"] == 2.0 and out[1]["Ea"] == 2.0
        assert out[1]["b"] == 1.0

    def test_negative_a_channels_flagged(self):
        out = lookup_function("ARRPLUS_ade", [-1.2e-34, 1.8, 0.003])
        assert all(c["negative-A"] is True for c in out)

    def test_positive_a_channels_not_flagged(self):
        out = lookup_function("ARRPLUS_ade", [1.2e-34, 1.8, 0.003])
        assert all("negative-A" not in c for c in out)


# ── gc-troe-branch, plain mode (ex simplified-Troe falloff) ────────────

class TestGcTroeBranchPlain:
    """The 41 native-falloff rows, exactified with the explicit-N Troe1 core."""

    def test_gcjplpr_aa(self):
        args = [4.00e-28, 2.8e-10, 0.6]  # fullchem.eqn row
        out = lookup_function("GCJPLPR_aa", args)
        assert out["class"] == "gc-troe-branch" and out["mode"] == "plain"
        assert out["low-A"] == 4.00e-28 and out["low-b"] == 0.0 and out["low-Ea"] == 0.0
        assert out["high-A"] == 2.8e-10 and out["high-Ea"] == 0.0
        assert out["Fc"] == 0.6 and out["N"] == 1.0  # N=1 per the Fortran body

        def fortran(T, M):
            rlow, rhigh, fv = args[0] * M, args[1], args[2]
            return rlow * fv ** (1 / (1 + math.log10(rlow / rhigh) ** 2)) / (1 + rlow / rhigh)

        assert_matches_on_grid(lambda T, M: troe1(out, T, M), fortran)

    def test_gcjplpr_aba(self):
        args = [1.80e-30, 3.0, 2.8e-11, 0.6]
        out = lookup_function("GCJPLPR_aba", args)
        assert out["low-b"] == -3.0  # (300/T)^3 -> b = -3, A kept at the 300 K value
        assert out["low-A"] == 1.80e-30

        def fortran(T, M):
            a1, b1, a2, fv = args
            rlow = a1 * (300.0 / T) ** b1 * M
            return rlow * fv ** (1 / (1 + math.log10(rlow / a2) ** 2)) / (1 + rlow / a2)

        assert_matches_on_grid(lambda T, M: troe1(out, T, M), fortran)

    def test_gcjplpr_abab(self):
        args = [1.90e-31, 3.4, 4.0e-12, 0.3, 0.6]
        out = lookup_function("GCJPLPR_abab", args)
        assert out["low-b"] == -3.4 and out["high-b"] == -0.3
        assert out["high-A"] == 4.0e-12 and out["Fc"] == 0.6

        def fortran(T, M):
            a1, b1, a2, b2, fv = args
            rlow = a1 * (300.0 / T) ** b1 * M
            rhigh = a2 * (300.0 / T) ** b2
            return rlow * fv ** (1 / (1 + math.log10(rlow / rhigh) ** 2)) / (1 + rlow / rhigh)

        assert_matches_on_grid(lambda T, M: troe1(out, T, M), fortran)

    def test_gcjplpr_abcabc(self):
        args = [9.05e-05, 3.4, -10900.0, 1.90e15, 0.3, -10900.0, 0.6]
        out = lookup_function("GCJPLPR_abcabc", args)
        assert out["low-A"] == 9.05e-05 and out["low-b"] == -3.4
        assert out["low-Ea"] == 10900.0  # exp(-10900/T) -> Ea = +10900
        assert out["high-A"] == 1.90e15 and out["high-Ea"] == 10900.0

        def fortran(T, M):
            a1, b1, c1, a2, b2, c2, fv = args
            rlow = a1 * (300.0 / T) ** b1 * math.exp(c1 / T) * M
            rhigh = a2 * (300.0 / T) ** b2 * math.exp(c2 / T)
            return rlow * fv ** (1 / (1 + math.log10(rlow / rhigh) ** 2)) / (1 + rlow / rhigh)

        assert_matches_on_grid(lambda T, M: troe1(out, T, M), fortran)

    def test_gc_pan_abab_classic_n(self):
        """GC_PAN uses the classic broadening exponent nc = 0.75-1.27*log10(cf)."""
        args = [1.10e-5, -10100.0, 1.90e17, -14100.0, 0.3]
        out = lookup_function("GC_PAN_abab", args)
        assert out["N"] == pytest.approx(0.75 - 1.27 * math.log10(0.3), abs=0)
        assert out["low-Ea"] == 10100.0 and out["high-Ea"] == 14100.0

        def fortran(T, M):
            a0, b0, a1, b1, cf = args
            k0 = a0 * math.exp(b0 / T) * M
            k1 = a1 * math.exp(b1 / T)
            nc = 0.75 - 1.27 * math.log10(cf)
            f = 10.0 ** (math.log10(cf) / (1 + (math.log10(k0 / k1) / nc) ** 2))
            return k0 * k1 * f / (k0 + k1)

        assert_matches_on_grid(lambda T, M: troe1(out, T, M), fortran)

    def test_gc_pan_acac_positive_b(self):
        """(T/300)^c0 maps to b = +c0 directly (A stays the 300 K value)."""
        args = [2.591e-28, -6.87, 1.125e-11, -1.105, 0.3]
        out = lookup_function("GC_PAN_acac", args)
        assert out["low-A"] == 2.591e-28 and out["low-b"] == -6.87
        assert out["high-A"] == 1.125e-11 and out["high-b"] == -1.105
        assert out["N"] == pytest.approx(0.75 - 1.27 * math.log10(0.3), abs=0)

        def fortran(T, M):
            a0, c0, a1, c1, cf = args
            k0 = a0 * (T / 300.0) ** c0 * M
            k1 = a1 * (T / 300.0) ** c1
            nc = 0.75 - 1.27 * math.log10(cf)
            f = 10.0 ** (math.log10(cf) / (1 + (math.log10(k0 / k1) / nc) ** 2))
            return k0 * k1 * f / (k0 + k1)

        assert_matches_on_grid(lambda T, M: troe1(out, T, M), fortran)


# ── gc-troe-branch, branch mode ───────────────────────────────────────

class TestGcTroeBranchNitAlk:
    """GC_NIT/GC_ALK share the fixed Troe1 core low=2e-22*exp(n)*[M],
    high=0.43*(T/298)^-8, Fc=0.41, N=1; k_arr = a0*(x0-T*y0)*exp(b0/T)."""

    ARGS = [2.7e-12, 350.0, 1.421, 6.0, 1.0, 0.0]

    def test_nit_params(self):
        out = lookup_function("GC_NIT", self.ARGS)
        assert out["class"] == "gc-troe-branch" and out["mode"] == "branch"
        assert out["family"] == "GC_NIT"
        assert out["low-A"] == pytest.approx(2.0e-22 * math.exp(6.0), abs=0)
        assert out["high-A"] == 0.43 and out["high-b"] == -8.0
        assert out["high-Tref"] == 298.0  # (T/298)^-8, not (T/300)
        assert out["Fc"] == 0.41 and out["N"] == 1.0
        assert out["branch"] == "K" and out["D"] == 1.421
        assert out["arr-A"] == 2.7e-12 and out["arr-c"] == 350.0
        assert out["arr-x0"] == 1.0 and out["arr-y0"] == 0.0
        assert out["clamp"] == "max0"

    def test_alk_branch_is_d(self):
        out = lookup_function("GC_ALK", self.ARGS)
        assert out["family"] == "GC_ALK" and out["branch"] == "D"
        assert out["D"] == 1.421

    def test_nit_matches_fortran(self):
        a0, b0, c0, n, x0, y0 = self.ARGS
        out = lookup_function("GC_NIT", self.ARGS)

        def fortran(T, M):
            k0 = 2.0e-22 * math.exp(n) * M
            pr = k0 / (0.43 * (T / 298.0) ** -8.0)
            K = (k0 / (1.0 + pr)) * 0.41 ** (1.0 / (1.0 + math.log10(pr) ** 2))
            return max(a0 * (x0 - T * y0) * math.exp(b0 / T) * K / (K + c0), 0.0)

        assert_matches_on_grid(lambda T, M: gc_troe_branch_k(out, T, M), fortran)

    def test_alk_matches_fortran(self):
        a0, b0, c0, n, x0, y0 = self.ARGS
        out = lookup_function("GC_ALK", self.ARGS)

        def fortran(T, M):
            k0 = 2.0e-22 * math.exp(n) * M
            pr = k0 / (0.43 * (T / 298.0) ** -8.0)
            K = (k0 / (1.0 + pr)) * 0.41 ** (1.0 / (1.0 + math.log10(pr) ** 2))
            return max(a0 * (x0 - T * y0) * math.exp(b0 / T) * c0 / (K + c0), 0.0)

        assert_matches_on_grid(lambda T, M: gc_troe_branch_k(out, T, M), fortran)

    def test_channels_sum_to_k_arr(self):
        nit = lookup_function("GC_NIT", self.ARGS)
        alk = lookup_function("GC_ALK", self.ARGS)
        for T, M in STATES:
            tot = (gc_troe_branch_k(nit, T, M) + gc_troe_branch_k(alk, T, M))
            karr = (2.7e-12 * (1.0 - T * 0.0) * math.exp(350.0 / T))
            assert tot == pytest.approx(karr, rel=1e-12, abs=0), (T, M)

    def test_max0_clamp_active_row(self):
        """Real fullchem row with x0 = -0.1644, y0 = -7.05e-4: k_arr < 0 at
        low T, so MAX(k, 0) must zero the rate."""
        args = [2.7e-12, 3.50e2, 1.421, 6.0, -0.1644, -7.05e-4]
        out = lookup_function("GC_NIT", args)
        assert out["arr-x0"] == -0.1644 and out["arr-y0"] == -7.05e-4
        T = 200.0  # x0 - T*y0 = -0.1644 + 0.141 < 0
        assert out["arr-x0"] - T * out["arr-y0"] < 0.0
        assert gc_troe_branch_k(out, T, 2.46e19) == 0.0

        def fortran(T, M):
            a0, b0, c0, n, x0, y0 = args
            k0 = 2.0e-22 * math.exp(n) * M
            pr = k0 / (0.43 * (T / 298.0) ** -8.0)
            K = (k0 / (1.0 + pr)) * 0.41 ** (1.0 / (1.0 + math.log10(pr) ** 2))
            return max(a0 * (x0 - T * y0) * math.exp(b0 / T) * K / (K + c0), 0.0)

        assert_matches_on_grid(lambda t, m: gc_troe_branch_k(out, t, m), fortran)


class TestGcTroeBranchRo2no:
    """GC_RO2NO_A2/B2_aca: K = Troe1(1.94e-22*exp(0.97*a1)*[M],
    0.826*(300/T)^8.1, 0.411, N=1), D = 1."""

    ARGS = [2.70e-12, 350.0, 4.5]

    def test_a2_params(self):
        out = lookup_function("GC_RO2NO_A2_aca", self.ARGS)
        assert out["class"] == "gc-troe-branch" and out["mode"] == "branch"
        assert out["low-A"] == pytest.approx(1.94e-22 * math.exp(0.97 * 4.5), abs=0)
        assert out["low-b"] == 0.0 and out["low-Ea"] == 0.0
        assert out["high-A"] == 0.826 and out["high-b"] == -8.1
        assert "high-Tref" not in out  # 300 K reference
        assert out["Fc"] == 0.411 and out["N"] == 1.0
        assert out["branch"] == "K" and out["D"] == 1.0
        assert out["arr-A"] == 2.70e-12 and out["arr-c"] == 350.0
        assert "arr-x0" not in out and "arr-y0" not in out

    def test_b2_branch_is_d(self):
        out = lookup_function("GC_RO2NO_B2_aca", self.ARGS)
        assert out["branch"] == "D" and out["D"] == 1.0

    def test_a2_matches_fortran(self):
        a0, c0, a1 = self.ARGS
        out = lookup_function("GC_RO2NO_A2_aca", self.ARGS)

        def fortran(T, M):
            k_arr = a0 * math.exp(c0 / T)
            xxyn = 1.94e-22 * math.exp(0.97 * a1) * M
            yyyn = 0.826 * (300.0 / T) ** 8.1
            rarb = (xxyn / (1.0 + xxyn / yyyn)) * 0.411 ** (
                1.0 / (1.0 + math.log10(xxyn / yyyn) ** 2))
            return k_arr * rarb / (1.0 + rarb)

        assert_matches_on_grid(lambda T, M: gc_troe_branch_k(out, T, M), fortran)

    def test_b2_matches_fortran(self):
        a0, c0, a1 = self.ARGS
        out = lookup_function("GC_RO2NO_B2_aca", self.ARGS)

        def fortran(T, M):
            k_arr = a0 * math.exp(c0 / T)
            xxyn = 1.94e-22 * math.exp(0.97 * a1) * M
            yyyn = 0.826 * (300.0 / T) ** 8.1
            rarb = (xxyn / (1.0 + xxyn / yyyn)) * 0.411 ** (
                1.0 / (1.0 + math.log10(xxyn / yyyn) ** 2))
            return k_arr * (1.0 / (1.0 + rarb))

        assert_matches_on_grid(lambda T, M: gc_troe_branch_k(out, T, M), fortran)

    def test_channels_sum_to_k_arr(self):
        a2 = lookup_function("GC_RO2NO_A2_aca", self.ARGS)
        b2 = lookup_function("GC_RO2NO_B2_aca", self.ARGS)
        for T, M in STATES:
            tot = gc_troe_branch_k(a2, T, M) + gc_troe_branch_k(b2, T, M)
            assert tot == pytest.approx(2.70e-12 * math.exp(350.0 / T), rel=1e-12, abs=0), (T, M)


# ── gc-jpl ────────────────────────────────────────────────────────────

class TestGcJplEq:
    """GCJPLEQ_acabab: k = Troe1(low, high, fv, N=1) / (a0*exp(c0/T))."""

    ARGS = [2.16e-27, 8537.0, 1.90e-32, 3.6, 3.7e-12, 1.6, 0.6]

    def test_params(self):
        out = lookup_function("GCJPLEQ_acabab", self.ARGS)
        assert out["class"] == "gc-jpl" and out["mode"] == "eq"
        assert out["low-A"] == 1.90e-32 and out["low-b"] == -3.6
        assert out["high-A"] == 3.7e-12 and out["high-b"] == -1.6
        assert out["Fc"] == 0.6 and out["N"] == 1.0
        assert out["back-A"] == 2.16e-27 and out["back-c"] == 8537.0

    def test_matches_fortran(self):
        a0, c0, a1, b1, a2, b2, fv = self.ARGS
        out = lookup_function("GCJPLEQ_acabab", self.ARGS)

        def fortran(T, M):
            rlow = a1 * (300.0 / T) ** b1 * M
            rhigh = a2 * (300.0 / T) ** b2
            fwd = rlow * fv ** (1 / (1 + math.log10(rlow / rhigh) ** 2)) / (1 + rlow / rhigh)
            return fwd / (a0 * math.exp(c0 / T))

        assert_matches_on_grid(lambda T, M: gc_jpl_k(out, T, M), fortran)


class TestGcJplAc:
    """GCJPLAC_ababac: k = a3*exp(c3/T)*(1 - Troe1(low, high)/high(T))."""

    ARGS = [3.4e-31, 1.6, 2.3e-11, 0.2, 5.3e-12, 2.0e2, 0.6]  # NO2 + O row

    def test_params(self):
        out = lookup_function("GCJPLAC_ababac", self.ARGS)
        assert out["class"] == "gc-jpl" and out["mode"] == "ac"
        assert out["low-A"] == 3.4e-31 and out["low-b"] == -1.6
        assert out["high-A"] == 2.3e-11 and out["high-b"] == -0.2
        assert out["Fc"] == 0.6 and out["N"] == 1.0
        assert out["act-A"] == 5.3e-12 and out["act-c"] == 2.0e2

    def test_matches_fortran(self):
        a1, b1, a2, b2, a3, c3, fv = self.ARGS
        out = lookup_function("GCJPLAC_ababac", self.ARGS)

        def fortran(T, M):
            rlow = a1 * (300.0 / T) ** b1 * M
            rhigh = a2 * (300.0 / T) ** b2
            k1 = rlow * fv ** (1 / (1 + math.log10(rlow / rhigh) ** 2)) / (1 + rlow / rhigh)
            return a3 * math.exp(c3 / T) * (1.0 - k1 / rhigh)

        assert_matches_on_grid(lambda T, M: gc_jpl_k(out, T, M), fortran)

    def test_activation_dominates_at_low_m(self):
        """As M -> 0, Troe1 -> 0 and k -> the bare activation Arrhenius rate."""
        out = lookup_function("GCJPLAC_ababac", self.ARGS)
        T = 298.15
        assert gc_jpl_k(out, T, 1.0e-30) == pytest.approx(
            5.3e-12 * math.exp(200.0 / T), rel=1e-6, abs=0)


# ── gc-rational-M ─────────────────────────────────────────────────────

class TestGcRationalM:
    def test_epo(self):
        """k = a1*exp(e1/T)/(1 + m1*[M])."""
        args = [1.05e-11, 390.0, 2.49e-19]
        out = lookup_function("GC_EPO_a", args)
        assert out["class"] == "gc-rational-M" and out["family"] == "GC_EPO_a"
        assert out["num0"] == [1.05e-11] and out["num0c"] == [390.0]
        assert "num1" not in out  # empty slot omitted
        assert out["den0"] == [1.0] and out["den0d"] == [0.0]
        assert out["den1"] == [2.49e-19] and out["den1d"] == [0.0]

        def fortran(T, M):
            a1, e1, m1 = args
            return a1 * math.exp(e1 / T) / (1.0 + m1 * M)

        assert_matches_on_grid(lambda T, M: gc_rational_M_k(out, T, M), fortran)

    def test_glyxno3(self):
        """k = a0*exp(c0/T)*([O2]+3.5e18)/(2*[O2]+3.5e18), [O2] = 0.2095*[M]."""
        args = [1.40e-12, -1860.0]
        out = lookup_function("GC_GLYXNO3_ac", args)
        assert out["num0"] == [1.40e-12 * 3.5e18] and out["num1"] == [pytest.approx(0.2095 * 1.40e-12, abs=0)]
        assert out["den0"] == [3.5e18] and out["den1"] == [pytest.approx(0.419, abs=0)]  # 2*0.2095

        def fortran(T, M):
            a0, c0 = args
            o2 = 0.2095 * M
            return a0 * math.exp(c0 / T) * (o2 + 3.5e18) / (2.0 * o2 + 3.5e18)

        assert_matches_on_grid(lambda T, M: gc_rational_M_k(out, T, M), fortran)

    def test_dmsoh_two_term_denominator(self):
        """k = a0*exp(c0/T)*0.2095*[M] / (1 + a1*exp(c1/T)*0.2095)."""
        args = [8.20e-39, 5376.0, 1.05e-5, 3644.0]
        out = lookup_function("GC_DMSOH_acac", args)
        assert "num0" not in out  # zeroth-order numerator empty
        assert out["num1"] == [pytest.approx(0.2095 * 8.20e-39, abs=0)]
        assert out["den0"] == [1.0, pytest.approx(0.2095 * 1.05e-5, abs=0)]  # 2 terms
        assert out["den0d"] == [0.0, 3644.0]
        assert "den1" not in out

        def fortran(T, M):
            a0, c0, a1, c1 = args
            k0 = a0 * math.exp(c0 / T)
            k1 = a1 * math.exp(c1 / T)
            return k0 * M * 0.2095 / (1.0 + k1 * 0.2095)

        assert_matches_on_grid(lambda T, M: gc_rational_M_k(out, T, M), fortran)


# ── gc-arr-mobius ─────────────────────────────────────────────────────

class TestGcArrMobiusIso:
    """GC_ISO1/2: X = (d0/f0)*exp((e0-g0)/T)*exp(1e8/T^3)."""

    ARGS = [1.0e-11, 3.90e2, 2.26e-1, 2.22e9, -7.160e3, 1.75e14, -9.054e3]

    def test_iso1_params(self):
        out = lookup_function("GC_ISO1", self.ARGS)
        assert out["class"] == "gc-arr-mobius" and out["branch"] == "1"
        assert out["A"] == 1.0e-11 and out["c"] == 390.0
        assert out["u0"] == 1.0 and out["u1"] == pytest.approx(1.0 - 2.26e-1, abs=0)
        assert out["v0"] == 1.0 and out["v1"] == 1.0
        assert out["X-A"] == pytest.approx(2.22e9 / 1.75e14, abs=0)
        assert out["X-gamma"] == 0.0
        assert out["X-delta"] == pytest.approx(-7.160e3 - (-9.054e3), abs=0)
        assert out["X-eps"] == 1.0e8

    def test_iso2_params(self):
        out = lookup_function("GC_ISO2", self.ARGS)
        assert out["branch"] == "2"
        assert out["u0"] == 0.0 and out["u1"] == 2.26e-1

    def test_iso1_matches_fortran(self):
        a0, b0, c0, d0, e0, f0, g0 = self.ARGS
        out = lookup_function("GC_ISO1", self.ARGS)

        def fortran(T, _M):
            k0 = d0 * math.exp(e0 / T) * math.exp(1.0e8 / T ** 3)
            k1 = f0 * math.exp(g0 / T)
            return a0 * math.exp(b0 / T) * (1.0 - c0 * k0 / (k0 + k1))

        assert_matches_on_grid(lambda T, M: gc_arr_mobius_k(out, T), fortran)

    def test_iso2_matches_fortran(self):
        a0, b0, c0, d0, e0, f0, g0 = self.ARGS
        out = lookup_function("GC_ISO2", self.ARGS)

        def fortran(T, _M):
            k0 = d0 * math.exp(e0 / T) * math.exp(1.0e8 / T ** 3)
            k1 = f0 * math.exp(g0 / T)
            return a0 * math.exp(b0 / T) * c0 * k0 / (k0 + k1)

        assert_matches_on_grid(lambda T, M: gc_arr_mobius_k(out, T), fortran)

    def test_channels_sum_to_parent(self):
        iso1 = lookup_function("GC_ISO1", self.ARGS)
        iso2 = lookup_function("GC_ISO2", self.ARGS)
        for T, _M in STATES:
            tot = gc_arr_mobius_k(iso1, T) + gc_arr_mobius_k(iso2, T)
            assert tot == pytest.approx(1.0e-11 * math.exp(390.0 / T), rel=1e-12, abs=0), T


class TestGcArrMobiusTbranch:
    """k = a0*exp(c0/T)/(1 + a1*exp(c1/T)); X IS the Fortran k1 = a1*exp(c1/T)
    (X-A = a1, v1 = 1) — the denominator must be 1 + X, never 1 + a1*X
    (run-1 regression: a1 in both slots squared it and skewed the two
    MO2 + MO2 channels by 91.2% / 68.6% at 273-312 K)."""

    ARGS = [9.50e-14, 390.0, 2.62e1, -1130.0]

    def test_params_and_value(self):
        args = self.ARGS
        out = lookup_function("GC_TBRANCH_1_acac", args)
        assert out["class"] == "gc-arr-mobius"
        assert out["u0"] == 1.0 and out["u1"] == 0.0
        assert out["v0"] == 1.0 and out["v1"] == 1.0  # NOT a1 (denominator is 1+X)
        assert out["X-A"] == 2.62e1 and out["X-delta"] == -1130.0
        assert out["X-gamma"] == 0.0 and out["X-eps"] == 0.0
        assert "clamp-num" not in out

        def fortran(T, _M):
            a0, c0, a1, c1 = args
            return a0 * math.exp(c0 / T) / (1.0 + a1 * math.exp(c1 / T))

        assert_matches_on_grid(lambda T, M: gc_arr_mobius_k(out, T), fortran)

    def test_both_channels_match_fortran_run1_regression(self):
        """The two fullchem.eqn MO2 + MO2 rows (lines 548-549), each with its
        own (a1, c1), against the Fortran body at the run-1 verifier states:
        T = 273.15/298.15/312.15 K, [M] = 2.4615e19/1.2147e19 cm-3."""
        rows = [
            # (args, equation fragment from fullchem.eqn)
            ([9.50e-14, 390.0, 2.62e1, -1130.0], "MOH"),       # MO2+MO2 -> MOH+CH2O+O2
            ([9.50e-14, 390.0, 4.0e-2, 1130.0], "2 CH2O"),     # MO2+MO2 -> 2CH2O+2HO2
        ]
        states = [(T, M) for T in (273.15, 298.15, 312.15)
                  for M in (2.4615e19, 1.2147e19)]
        for args, _frag in rows:
            out = lookup_function("GC_TBRANCH_1_acac", args)
            a0, c0, a1, c1 = args
            for T, M in states:
                want = a0 * math.exp(c0 / T) / (1.0 + a1 * math.exp(c1 / T))
                assert gc_arr_mobius_k(out, T) == pytest.approx(want, rel=1e-12, abs=0), \
                    (args, T, M)


class TestGcArrMobiusGlycohHacoh:
    """A channel: numerator max(1 - X, 0); B channel: 1 - max(1 - X, 0)
    = min(X, 1) -> clamp-num 'min1'."""

    GLYCOH_ARGS = [8.00e-12]
    HACOH_ARGS = [2.00e-12, 320.0]

    def test_glycoh_a_params(self):
        out = lookup_function("GC_GLYCOH_A_a", self.GLYCOH_ARGS)
        assert out["class"] == "gc-arr-mobius" and out["branch"] == "A"
        assert out["u0"] == 1.0 and out["u1"] == -1.0
        assert out["v0"] == 1.0 and out["v1"] == 0.0
        assert out["X-A"] == 11.0729 and out["X-gamma"] == pytest.approx(-1.0 / 73.0, abs=0)
        assert out["clamp-num"] == "max0"

    def test_glycoh_b_params(self):
        out = lookup_function("GC_GLYCOH_B_a", self.GLYCOH_ARGS)
        assert out["branch"] == "B"
        assert out["u0"] == 0.0 and out["u1"] == 1.0
        assert out["clamp-num"] == "min1"

    def test_glycoh_matches_fortran(self):
        for name, which in (("GC_GLYCOH_A_a", "A"), ("GC_GLYCOH_B_a", "B")):
            out = lookup_function(name, self.GLYCOH_ARGS)

            def fortran(T, _M):
                frac = max(1.0 - 11.0729 * math.exp(-T / 73.0), 0.0)
                return self.GLYCOH_ARGS[0] * (frac if which == "A" else 1.0 - frac)

            assert_matches_on_grid(lambda T, M: gc_arr_mobius_k(out, T), fortran)

    def test_hacoh_matches_fortran(self):
        a0, c0 = self.HACOH_ARGS
        for name, which in (("GC_HACOH_A_ac", "A"), ("GC_HACOH_B_ac", "B")):
            out = lookup_function(name, self.HACOH_ARGS)

            def fortran(T, _M):
                frac = max(1.0 - 23.7 * math.exp(-T / 60.0), 0.0)
                return a0 * math.exp(c0 / T) * (frac if which == "A" else 1.0 - frac)

            assert_matches_on_grid(lambda T, M: gc_arr_mobius_k(out, T), fortran)

    def test_channels_sum_to_prefactor(self):
        a = lookup_function("GC_GLYCOH_A_a", self.GLYCOH_ARGS)
        b = lookup_function("GC_GLYCOH_B_a", self.GLYCOH_ARGS)
        for T, _M in STATES:
            assert gc_arr_mobius_k(a, T) + gc_arr_mobius_k(b, T) == pytest.approx(8.00e-12, abs=0), T

    def test_clamps_active_below_crossover(self):
        """X = 11.0729*exp(-T/73) crosses 1 at T = 73*ln(11.0729) ~ 175.5 K;
        below that the A channel clamps to 0 and the B channel saturates at 1."""
        a = lookup_function("GC_GLYCOH_A_a", self.GLYCOH_ARGS)
        b = lookup_function("GC_GLYCOH_B_a", self.GLYCOH_ARGS)
        T = 150.0
        assert 11.0729 * math.exp(-T / 73.0) > 1.0
        assert gc_arr_mobius_k(a, T) == 0.0
        assert gc_arr_mobius_k(b, T) == pytest.approx(8.00e-12, abs=0)


# ── gc-ho2ho2 / gc-tunneling-plus (frozen schemas) ────────────────────

class TestGcHo2ho2:
    ARGS = [3.00e-13, 460.0, 2.1e-33, 920.0]

    def test_params_passthrough(self):
        out = lookup_function("GC_HO2HO2_acac", self.ARGS)
        assert out == {"cantera_type": "custom-rate", "class": "gc-ho2ho2",
                       "a0": 3.00e-13, "c0": 460.0, "a1": 2.1e-33, "c1": 920.0}

    def test_matches_fortran(self):
        a0, c0, a1, c1 = self.ARGS
        out = lookup_function("GC_HO2HO2_acac", self.ARGS)
        h2o = 1.0e17  # sample water number density [molec/cm3]

        def fortran(T, M):
            return ((a0 * math.exp(c0 / T) + a1 * math.exp(c1 / T) * M)
                    * (1.0 + 1.4e-21 * h2o * math.exp(2200.0 / T)))

        assert_matches_on_grid(lambda T, M: gc_ho2ho2_k(out, T, M, h2o), fortran)


class TestGcTunnelingPlus:
    def test_params_passthrough(self):
        out = lookup_function("TUNPLUS_abcde", [2.22e9, -7.160e3, 1.0e8, -0.0306, 1.1346e-4])
        assert out == {"cantera_type": "custom-rate", "class": "gc-tunneling-plus",
                       "a0": 2.22e9, "b0": -7.160e3, "c0": 1.0e8,
                       "d0": -0.0306, "e0": 1.1346e-4}

    def test_matches_fortran_including_clamp(self):
        args = [2.22e9, -7.160e3, 1.0e8, -0.0306, 1.1346e-4]
        out = lookup_function("TUNPLUS_abcde", args)

        def fortran(T, _M):
            a0, b0, c0, d0, e0 = args
            return max(a0 * (d0 + T * e0) * math.exp(b0 / T) * math.exp(c0 / T ** 3), 0.0)

        assert_matches_on_grid(lambda T, M: gc_tunneling_k(out, T), fortran)


# ── Trailing rate multipliers (KPP `NAME(...)*coef` rows) ─────────────

class TestRateCoefScale:
    """The AROMPN/BZPAN rows (`GC_PAN_abab(...)*0.67d0`, fullchem.eqn lines
    1620/1644): the coef arrives as ``lookup_function(..., coef=...)`` after
    the transformer hoists the trailing factor, and multiplies the final k
    via an exact ``scale`` key (Julia-port contract)."""

    ARGS = [1.10e-5, -10100.0, 1.90e17, -14100.0, 0.3]
    COEF = 0.67

    def test_custom_rate_gets_exact_scale_key(self):
        out = lookup_function("GC_PAN_abab", self.ARGS, coef=self.COEF)
        assert out["cantera_type"] == "custom-rate"
        assert out["scale"] == pytest.approx(self.COEF, rel=1e-15, abs=0)
        # scale composes with an explicit preexisting scale
        out2 = dict(out)
        out2["scale"] = 2.0
        from kpp_cantera_converter.parsers.rate_registry.base import _apply_coef
        assert _apply_coef(out2, self.COEF)["scale"] == pytest.approx(2.0 * self.COEF, abs=0)

    def test_scaled_k_matches_fortran(self):
        """k = 0.67 * GC_PAN_abab Fortran value at every sampled state."""
        args = self.ARGS
        out = lookup_function("GC_PAN_abab", args, coef=self.COEF)

        def fortran(T, M):
            a0, b0, a1, b1, cf = args
            k0 = a0 * math.exp(b0 / T) * M
            k1 = a1 * math.exp(b1 / T)
            nc = 0.75 - 1.27 * math.log10(cf)
            f = 10.0 ** (math.log10(cf) / (1 + (math.log10(k0 / k1) / nc) ** 2))
            return self.COEF * k0 * k1 * f / (k0 + k1)

        assert_matches_on_grid(
            lambda T, M: troe1(out, T, M) * out["scale"], fortran)

    def test_arrhenius_coef_folds_into_a(self):
        out = lookup_function("GCARR_ac", [3.00e-12, -1500.0], coef=0.5)
        assert out["A"] == pytest.approx(1.50e-12, rel=1e-15, abs=0)
        assert out["Ea"] == 1500.0 and "scale" not in out

    def test_coef_unity_is_noop(self):
        plain = lookup_function("GC_PAN_abab", self.ARGS)
        assert "scale" not in plain

    def test_unsupported_type_raises(self):
        from kpp_cantera_converter.parsers.rate_registry.base import _apply_coef
        with pytest.raises(ValueError, match="coefficient"):
            _apply_coef({"cantera_type": "falloff"}, 0.67)


class TestTrailingCoefHoist:
    """transformer._hoist_trailing_rate_coef: rewrite NAME(args)*coef into the
    leading coef*NAME(args) form the FunctionCall parser absorbs."""

    def test_hoists_d_notation(self):
        from kpp_cantera_converter.transformer import _hoist_trailing_rate_coef
        raw = "GC_PAN_abab(1.10d-5, -10100.0d0, 1.90d+17, -14100.0d0, 0.3d0)*0.67d0"
        assert _hoist_trailing_rate_coef(raw) == \
            "0.67d0 * GC_PAN_abab(1.10d-5, -10100.0d0, 1.90d+17, -14100.0d0, 0.3d0)"

    def test_noop_for_plain_call(self):
        from kpp_cantera_converter.transformer import _hoist_trailing_rate_coef
        raw = "GCARR_ac(3.00d-12, -1500.0d0)"
        assert _hoist_trailing_rate_coef(raw) == raw

    def test_noop_for_inline_expression(self):
        from kpp_cantera_converter.transformer import _hoist_trailing_rate_coef
        # trailing multiplier on a NON-call expression must not be touched
        # (inline rates keep their synthetic-variable mapping)
        raw = "2.91d-13 * EXP( 1300.0d0 / TEMP ) * 0.82d0"
        assert _hoist_trailing_rate_coef(raw) == raw

    def test_hoisted_form_feeds_coef_through_parser(self):
        """End-to-end: hoist -> parse -> lookup yields the scale key."""
        from kpp_cantera_converter.transformer import _hoist_trailing_rate_coef
        from kpp_cantera_converter.parsers.function_call_parser import parse_rate_expression
        raw = "GC_PAN_abab(1.10d-5, -10100.0d0, 1.90d+17, -14100.0d0, 0.3d0)*0.67d0"
        hoisted = _hoist_trailing_rate_coef(raw)
        parsed = parse_rate_expression(hoisted)
        (call,) = parsed["calls"]
        assert call.coef == pytest.approx(0.67, rel=1e-15, abs=0)
        out = lookup_function(call.name, call.args, coef=call.coef)
        assert out["scale"] == pytest.approx(0.67, rel=1e-15, abs=0)


# ── Full-precision emission (ExactFloat) ──────────────────────────────

class TestExactFloatEmission:
    """gc-* builder scalars are ExactFloat-wrapped; the writer emits repr(x)."""

    def test_builders_wrap_scalars(self):
        from kpp_cantera_converter.parsers.rate_registry.base import ExactFloat
        out = lookup_function("GC_PAN_abab",
                              [1.10e-5, -10100.0, 1.90e17, -14100.0, 0.3])
        for key in ("low-A", "low-b", "low-Ea", "high-A", "high-Ea", "Fc", "N"):
            assert isinstance(out[key], ExactFloat), key
        out = lookup_function("GC_TBRANCH_1_acac", [9.50e-14, 390.0, 2.62e1, -1130.0])
        for key in ("A", "c", "u0", "u1", "v0", "v1", "X-A", "X-gamma", "X-delta", "X-eps"):
            assert isinstance(out[key], ExactFloat), key
        out = lookup_function("GC_NIT", [2.7e-12, 350.0, 1.421, 6.0, 1.0, 0.0])
        for key in ("low-A", "high-A", "high-Tref", "D", "arr-A", "arr-c", "arr-x0", "arr-y0"):
            assert isinstance(out[key], ExactFloat), key

    def test_native_arrhenius_rows_stay_plain_float(self):
        from kpp_cantera_converter.parsers.rate_registry.base import ExactFloat
        out = lookup_function("GC_RO2NO_A1_ac", [3.00e-12, -1500.0])
        assert out["cantera_type"] == "arrhenius"
        assert not isinstance(out["A"], ExactFloat)

    def test_writer_repr_round_trip(self):
        """Values needing >5 significant figures emit at full precision."""
        from kpp_cantera_converter.writer import CanteraYamlWriter, _exact_float_str
        from kpp_cantera_converter.parsers.rate_registry.base import ExactFloat
        # N = 0.75-1.27*log10(0.3): 4-decimal rounding was worth 1.4e-4 rel
        n_val = 0.75 - 1.27 * math.log10(0.3)
        assert _exact_float_str(ExactFloat(n_val)) == repr(n_val)
        assert float(_exact_float_str(ExactFloat(n_val))) == n_val
        # exponent-only reprs (no decimal point, e.g. repr(1e16) == '1e+16')
        # keep a dot so YAML 1.1 resolvers see a float
        assert _exact_float_str(ExactFloat(1.0e16)) == "1.0e+16"
        assert _exact_float_str(ExactFloat(26.2)) == "26.2"
        # and the writer's yaml emits it round-trip-able
        w = CanteraYamlWriter()
        doc = {"species": [], "reactions": [{
            "equation": "A => B", "rate-constant": {
                "type": "custom-rate", "rate_class": "gc-troe-branch",
                "N": ExactFloat(n_val)}}]}
        y = YAML(typ="safe", pure=True)
        text = w.to_yaml(doc, units=None)
        loaded = y.load(text)["reactions"][0]
        assert loaded["N"] == n_val


# ── Error handling ────────────────────────────────────────────────────

class TestErrors:
    def test_unknown_function_raises(self):
        with pytest.raises(ValueError, match="UNKNOWN_FUNC"):
            lookup_function("UNKNOWN_FUNC", [1.0, 2.0])

    def test_wrong_arg_count_raises(self):
        with pytest.raises(ValueError, match="GCARR_ac"):
            lookup_function("GCARR_ac", [1.0])  # needs 2 args

    def test_case_insensitive_fallback(self):
        out = lookup_function("gcarr_ac", [3.00e-12, -1500.0])
        assert out["cantera_type"] == "arrhenius"
