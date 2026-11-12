"""Tests for the WRF-Chem rate-function registry (parsers/rate_registry/wrf.py).

Expected values are derived independently from the Fortran bodies
(util/WRF_conform/WRFUserRateLaws.f90 + mechanism-local #INLINE F90_RATES blocks),
so sign conventions (WRF ARR2: Ea = +B, exp(-B/T)) and the fixed-Fc Troe
absorption rules are pinned here.
"""

import math

import pytest

from kpp_cantera_converter.parsers.rate_registry import lookup_function


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def troe_k(params, T, M):
    """Evaluate a wrf-troe-fc param dict: kinf*Pr/(1+Pr)*Fc^(1/(1+(log10 Pr/N)^2))."""
    k0 = params["low-A"] * (T / 300.0) ** params["low-b"] * math.exp(
        -params["low-Ea"] / T) * M
    kinf = params["high-A"] * (T / 300.0) ** params["high-b"] * math.exp(
        -params["high-Ea"] / T)
    pr = k0 / kinf
    return kinf * (pr / (1 + pr)) * params["Fc"] ** (1 / (1 + (math.log10(pr) / params["N"]) ** 2))


# ---------------------------------------------------------------------------
# shared WRF_conform laws
# ---------------------------------------------------------------------------

class TestSharedLaws:
    def test_arr2_wrf_sign(self):
        """WRF ARR2: k = A*exp(-B/T) -> Ea = +B in K (GEOS-Chem flips the sign)."""
        out = lookup_function("ARR2", [1.2e-12, 300.0, None])
        assert out == {"cantera_type": "arrhenius", "A": 1.2e-12, "b": 0.0, "Ea": 300.0}

    def test_arr(self):
        """ARR(a,b,c,T) = a*exp(-b/T)*(T/300)^c -> A'=a*300^-c, b'=c, Ea=b."""
        out = lookup_function("ARR", [6.0e-34, 0.0, -2.4, None])
        assert out["A"] == pytest.approx(6.0e-34 * 300.0**2.4)
        assert out["b"] == pytest.approx(-2.4)
        assert out["Ea"] == 0.0

    def test_thermal_t2(self):
        out = lookup_function("THERMAL_T2", [1.2e-12, 492.0, None])
        assert out == {"cantera_type": "arrhenius", "A": 1.2e-12, "b": 2.0, "Ea": 492.0}

    def test_troe_fixed_fc(self):
        out = lookup_function("TROE", [1.8e-31, 3.2, 4.7e-12, 1.4, None, None])
        assert out["class"] == "wrf-troe-fc"
        assert out["low-A"] == 1.8e-31 and out["low-b"] == pytest.approx(-3.2)
        assert out["high-A"] == 4.7e-12 and out["high-b"] == pytest.approx(-1.4)
        assert out["Fc"] == 0.6 and out["N"] == 1.0

    def test_troee_absorption_exact(self):
        """TROEE(A,B,...) absorbs A*exp(-B/T) into BOTH limits; Pr is invariant, so the
        absorbed form must evaluate identically to the direct Fortran expression."""
        A, B, k0300, n, kinf300, m = 4.76e26, 10900.0, 1.8e-31, 3.2, 4.7e-12, 1.4
        out = lookup_function("TROEE", [A, B, k0300, n, kinf300, m, None, None])
        T, M = 298.0, 2.46e19
        # direct Fortran
        k0 = k0300 * (300.0 / T) ** n * M
        kinf = kinf300 * (300.0 / T) ** m
        pr = k0 / kinf
        direct = (A * math.exp(-B / T) * kinf * (pr / (1 + pr))
                  * 0.6 ** (1 / (1 + math.log10(pr) ** 2)))
        assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-12)

    def test_fall_explicit_fc(self):
        out = lookup_function("FALL", [2.6e-30, -1.2, -2.7, 1.1e-12, 1.3, -0.5, 0.4,
                                       None, None])
        assert out["Fc"] == pytest.approx(0.4)
        assert out["low-b"] == pytest.approx(-2.7) and out["low-Ea"] == pytest.approx(-1.2)
        assert out["high-b"] == pytest.approx(-0.5) and out["high-Ea"] == pytest.approx(1.3)

    def test_ep2_passthrough(self):
        out = lookup_function("EP2", [2.4e-14, 460.0, 2.7e-17, 2199.0, 6.5e-34, 1335.0,
                                      None, None])
        assert out == {"cantera_type": "custom-rate", "class": "wrf-ep2",
                       "a0": 2.4e-14, "c0": 460.0, "a2": 2.7e-17, "c2": 2199.0,
                       "a3": 6.5e-34, "c3": 1335.0}


# ---------------------------------------------------------------------------
# nmhc9.def locals
# ---------------------------------------------------------------------------

class TestNmhc9:
    def test_rjpl(self):
        out = lookup_function("RJPL", [1.8e-31, 3.2, 4.7e-12, 1.4, None, None])
        assert out["low-b"] == pytest.approx(-3.2) and out["Fc"] == 0.6

    def test_rjpleq_equilibrium_scaling(self):
        """RJPL(...)/(f*exp(g/T)): limits divided by f*exp(g/T) — exact; verify the
        evaluated k against the direct form."""
        k0300, q, ku300, r, f, g = 2.0e-30, 4.4, 1.4e-12, 0.7, 3.0e-27, 10990.0
        out = lookup_function("RJPLEQ", [k0300, q, ku300, r, None, None, f, g])
        T, M = 280.0, 3.1e19
        k0 = k0300 * (T / 300.0) ** (-q) * M
        kinf = ku300 * (T / 300.0) ** (-r)
        pr = k0 / kinf
        direct = ((kinf * (pr / (1 + pr)) * 0.6 ** (1 / (1 + math.log10(pr) ** 2)))
                  / (f * math.exp(g / T)))
        assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-12)

    def test_ralke_constant_kinf(self):
        out = lookup_function("RALKE", [8.0e-27, 3.5, 3.0e-11, 0.5, None, None])
        assert out["high-b"] == 0.0 and out["high-Ea"] == 0.0
        assert out["Fc"] == pytest.approx(0.5)

    def test_troe2(self):
        out = lookup_function("TROE2", [None, None, 0.933, 2.85e-30, -2.67, 3.13e-11, 363.0])
        assert out == {"cantera_type": "custom-rate", "class": "wrf-dransfield",
                       "beta": 0.933, "k0": 2.85e-30, "k0-b": -2.67,
                       "kinf": 3.13e-11, "Tc": 363.0}

    def test_rho2ho2_water_env(self):
        out = lookup_function("RHO2HO2", [None, None, None])
        assert out["class"] == "wrf-ho2ho2-h2o"
        assert out["rx1"] == 1.5e-12 and out["rx1-ea"] == -19.0
        assert out["rx3"] == 1.4e-21 and out["rx3-ea"] == -2200.0
        assert out["h2o"] == "H2O"

    def test_rch3ooooh_arrhenius(self):
        out = lookup_function("RCH3OOHOH", [None])
        assert out == {"cantera_type": "arrhenius", "A": 3.8e-12, "b": 0.0, "Ea": 200.0}

    def test_j_channel_with_multiplier(self):
        out = lookup_function("j", [None], raw_args=["Pj_PAN"], coef=3.7)
        assert out["class"] == "wrf-photolysis"
        assert out["channels"] == [{"name": "Pj_PAN", "scale": pytest.approx(3.7)}]

    def test_wrfphotcap(self):
        out = lookup_function("wrfphotcap", [1.0e-11, 0.20946, None],
                              raw_args=["1.0e-11", "0.20946", "Pj_O2"])
        assert out["cap"] == pytest.approx(1.0e-11)
        assert out["channels"] == [{"name": "Pj_O2", "scale": pytest.approx(0.20946)}]

    def test_wrfh2o_water_additive(self):
        out = lookup_function("wrfh2o", [2.5e-22, 1.8e-39])
        assert out["class"] == "wrf-ep3"
        assert out["a1"] == 2.5e-22 and out["a2"] == 1.8e-39 and out["bath"] == "H2O"


# ---------------------------------------------------------------------------
# cbmz locals
# ---------------------------------------------------------------------------

class TestCbmz:
    def test_peroxy_row(self):
        raw = ["1", "CH3O2", "ETHP", "RO2", "C2O3", "ANO2", "NAP",
               "ISOPP", "ISOPN", "ISOPO2", "XO2", "TEMP", "C_M"]
        out = lookup_function("peroxy", [1.0] + [None] * 12, raw_args=raw)
        assert out["class"] == "wrf-peroxy" and out["row"] == 1
        assert out["x1"] == "CH3O2" and out["x10"] == "XO2"
        assert out["a-diag"][0] == 2.5e-13 and out["b-diag"][5] == 1980.0
        assert out["a13"] == 1.3e-12 and out["b13"] == 640.0
        # The declared order covers the peroxy factor's extra concentration:
        # true order = Σν + 1, declared as {X_K: 2.0} on the row's own radical.
        assert out["kinetic-order"] == {"CH3O2": 2.0}
        raw7 = ["7"] + raw[1:]
        out7 = lookup_function("peroxy", [7.0] + [None] * 12, raw_args=raw7)
        assert out7["kinetic-order"] == {"ISOPP": 2.0}

    def test_arr3ms_three_body(self):
        out = lookup_function("ARR3MS", [3.8e-34, 2.3, None, None])
        assert out == {"cantera_type": "three-body", "A": 3.8e-34, "b": -2.3, "Ea": 0.0}

    def test_rk_2ho2_h2o_product_form(self):
        """(k1 + C_M*k2)*k3 folds to an EP3 sum: k1*k3 + C_M*k2*k3."""
        out = lookup_function("RK_2HO2_H2O", [None, None])
        assert out["a1"] == pytest.approx(2.3e-13 * 1.4e-21)
        assert out["c1"] == pytest.approx(-2800.0)
        assert out["a2"] == pytest.approx(1.7e-33 * 1.4e-21)
        assert out["c2"] == pytest.approx(-3200.0)

    def test_rk_co_ho_t_linear(self):
        """1.5e-13*(1+8.18e-23*T*M): b2=1 with a compensating ×300."""
        out = lookup_function("RK_CO_HO", [None, None])
        assert out["b2"] == 1.0
        assert out["a2"] == pytest.approx(1.5e-13 * 8.18e-23 * 300.0)

    def test_k46(self):
        out = lookup_function("k46", [None, None])
        assert out == {"cantera_type": "custom-rate", "class": "wrf-k46",
                       "k0": 7.2e-15, "k0-ea": -785.0, "k2": 4.1e-16, "k2-ea": -1440.0,
                       "k3": 1.9e-33, "k3-ea": -725.0}


# ---------------------------------------------------------------------------
# mozart locals + saprc99 mosaic
# ---------------------------------------------------------------------------

class TestMozartSaprc:
    def test_keff(self):
        out = lookup_function("Keff", [2.5e-11, -408.0, 0.0, None, None, None,
                                       0.0104, 0.0078])
        assert out == {"cantera_type": "custom-rate", "class": "wrf-keff",
                       "A0": 2.5e-11, "B0": -408.0, "C0": 0.0,
                       "y1": 0.0104, "y2": 0.0078, "nume": "NUME", "den": "DEN"}

    def test_keff2(self):
        out = lookup_function("Keff2", [2.64e-11, None, None, 0.016, 0.1672])
        assert out["class"] == "wrf-keff2"
        assert out["C0"] == 2.64e-11
        assert out["y1"] == 0.016 and out["y2"] == 0.1672

    def test_vbs_yield_indices(self):
        """vbs_yield(nume, den, vbs_ole2, vbs_c1000) * 5.4e-11: OLE2 (voc 4),
        C*1000 bin (bin 4): alpha_hi=0.2700, alpha_lo=0.3750, mw-ratio=120/250."""
        out = lookup_function("vbs_yield", [None] * 4,
                              raw_args=["nume", "den", "vbs_ole2", "vbs_c1000"],
                              coef=5.4e-11)
        assert out["class"] == "wrf-vbs-yield"
        assert out["prefactor"] == pytest.approx(5.4e-11)
        assert out["alpha-hi"] == pytest.approx(0.2700)
        assert out["alpha-lo"] == pytest.approx(0.3750)
        assert out["mw-ratio"] == pytest.approx(120.0 / 250.0)

    def test_usr9_h2o_env(self):
        out = lookup_function("usr9", [None, None, None])
        assert out["class"] == "wrf-usr9"
        assert out["ko"] == 2.3e-13 and out["ko-ea"] == -600.0
        assert out["kinf"] == 1.7e-33 and out["fc-ea"] == -2200.0
        assert out["h2o"] == "H2O"

    def test_usr23_fixed_fc_troe(self):
        out = lookup_function("usr23", [None, None])
        assert out["low-A"] == 3.0e-31 and out["low-b"] == pytest.approx(-3.3)
        assert out["high-A"] == 1.5e-12 and out["Fc"] == 0.6

    def test_usr24_lindemann_refit(self):
        """1.7e-42*e^{7810/T}*0.21M/(1+5.5e-31*e^{7460/T}*0.21M) = kinf*Pr/(1+Pr) with
        k0=1.155e-31*e^{7460/T} (0.21 folded in), kinf=(1.7e-42/5.5e-31)*e^{350/T}, F=1."""
        out = lookup_function("usr24", [None, None])
        T, M = 298.0, 2.46e19
        x = 5.5e-31 * math.exp(7460.0 / T) * 0.21 * M
        direct = 1.7e-42 * math.exp(7810.0 / T) * 0.21 * M / (1 + x)
        assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-10)

    def test_zero_placeholders(self):
        for name in ("usr16", "usr17", "usr17a", "usr26"):
            out = lookup_function(name, [None, None])
            assert out["A"] == 0.0 and out["b"] == 0.0 and out["Ea"] == 0.0


# ---------------------------------------------------------------------------
# cb05_sorg_vbs_aq: bare host-injected rate variable
# ---------------------------------------------------------------------------

class TestCb05SorgVbsAq:
    def test_rtdat_ae_so2_fixed_placeholder(self):
        """R198 SO2 => SULF: the rate is the bare Fortran variable rtdat_ae_so2 =
        RTDAT_AE(ISO2), filled at runtime by chem/aerorate_so2.F as a
        first-order aerosol-surface loss rate RS = AREA/(R/D + 4/(v*gamma))
        (gamma_SO2 = 1e-4 median, Jacob 2000). It depends on the host aerosol
        size distribution, so no closed form in (T, M) exists; the registry
        pins fixed k = 0.0 (WRF IAERORATE=0 equivalent). Lookup goes through
        the lowercase eqn spelling (case-insensitive registry fallback)."""
        out = lookup_function("rtdat_ae_so2", [])
        assert out == {"cantera_type": "arrhenius", "A": 0.0, "b": 0.0, "Ea": 0.0}

    def test_rtdat_ae_so2_bare_rate_resolves(self):
        """The bare-variable rate must resolve through resolve_geoschem_rate rather
        than fall to the SymPy path (which emitted a pseudo-species on both
        equation sides and an undeclared species in the YAML)."""
        from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

        channels = RateEquationSolver().resolve_geoschem_rate("rtdat_ae_so2")
        assert channels == [
            {"type": "arrhenius", "params": {"A": 0.0, "b": 0.0, "Ea_R": 0.0}}
        ]


# ---------------------------------------------------------------------------
# radm2/radm2sorg: bare host-injected rate variable
# ---------------------------------------------------------------------------

class TestRadm2RcN2O5:
    def test_rc_n2o5_fixed_placeholder(self):
        """R44 N2O5 = 2 HNO3: the rate is the bare Fortran variable rc_n2o5,
        computed host-side in chem/KPP/inc/radm2/kpp_mechd_ibu_radm2.inc
        (identical wiring in radm2sorg) as
        rc_n2o5 = 1/(3.6e4*exp(-(rh/0.28)**2.8) + 300) [1/s]
        with rh the clamped WRF saturation ratio, passed back into
        Update_RCONST as an extra argument. RH-dependent heterogeneous
        hydrolysis, so no closed form in (T, M) exists; the registry pins
        fixed k = 0.0 (WRF IAERORATE=0 equivalent). Lookup goes through the
        lowercase eqn spelling (case-insensitive registry fallback)."""
        out = lookup_function("rc_n2o5", [])
        assert out == {"cantera_type": "arrhenius", "A": 0.0, "b": 0.0, "Ea": 0.0}

    def test_rc_n2o5_bare_rate_resolves(self):
        """The bare-variable rate must resolve through resolve_geoschem_rate rather
        than fall to the SymPy path (which emitted a pseudo-species RC_N2O5 on
        both equation sides and a bogus A=1 row in the YAML)."""
        from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

        channels = RateEquationSolver().resolve_geoschem_rate("rc_n2o5")
        assert channels == [
            {"type": "arrhenius", "params": {"A": 0.0, "b": 0.0, "Ea_R": 0.0}}
        ]


# ---------------------------------------------------------------------------
# registry mechanics
# ---------------------------------------------------------------------------

class TestRegistryMechanics:
    def test_case_insensitive_lookup(self):
        """WRF .eqn files use lowercase usr_*/j spellings; the registry matches CI."""
        out = lookup_function("usr9", [None, None, None])
        assert out["class"] == "wrf-usr9"

    def test_unknown_function_raises(self):
        with pytest.raises(ValueError):
            lookup_function("NOT_A_RATE", [1.0])


# ---------------------------------------------------------------------------
# callsite prefactor (coef) folding
# ---------------------------------------------------------------------------

class TestCoefFolding:
    """A leading numeric multiplier (``X*FUNC(...)``) must scale the rate exactly.

    WRF folds fixed-trace-gas mole fractions (H2 580 ppb, O2 0.209) and
    multi-channel branching fractions into leading multipliers; the registry
    must carry them into the emitted parameters (2026-10-25 regression: every
    extractor silently dropped coef, suppressing cbmz/racm/saprc OH by ~1e6).
    """

    def test_arr3_fixed_h2_prefactor(self):
        """cbmz {032}: OH+M = HO2+H2O : 5.8D-7*ARR3(5.5D-12, 2000._dp, TEMP)."""
        out = lookup_function("ARR3", [5.5e-12, 2000.0, None], coef=5.8e-7)
        assert out["A"] == pytest.approx(5.8e-7 * 5.5e-12)
        assert out["Ea"] == 2000.0

    def test_arr2_o2_prefactor(self):
        """racm {050}: NO+NO+M{O2}=2NO2 : .20946e0*ARR2(3.30D-39, -530.0, TEMP)."""
        out = lookup_function("ARR2", [3.3e-39, -530.0, None], coef=0.20946)
        assert out["A"] == pytest.approx(0.20946 * 3.3e-39)
        assert out["Ea"] == -530.0

    def test_arr3ms_branch_fraction(self):
        """cbmz {021}: O3P+M = O3 branch : 0.21*ARR3MS(6.0D-34, 2.3, TEMP, M)."""
        out = lookup_function("ARR3MS", [6.0e-34, 2.3, None, None],
                              ["6.0e-34", "2.3", "TEMP", "M"], 0.21)
        assert out["A"] == pytest.approx(0.21 * 6.0e-34)
        assert out["b"] == pytest.approx(-2.3)

    def test_troe_limits_scale_together(self):
        """Both falloff limits scale by coef: Pr = k0*M/kinf is invariant."""
        out = lookup_function("TROE", [1.8e-31, 3.2, 4.7e-12, 1.4, None, None],
                              coef=3.7)
        assert out["low-A"] == pytest.approx(3.7 * 1.8e-31)
        assert out["high-A"] == pytest.approx(3.7 * 4.7e-12)
        assert out["low-A"] / out["high-A"] == pytest.approx(1.8e-31 / 4.7e-12)

    def test_ep3_terms_scale(self):
        out = lookup_function("EP3", [2.3e-13, -600.0, 1.7e-33, -1000.0, None, None],
                              coef=5.8e-7)
        assert out["a1"] == pytest.approx(5.8e-7 * 2.3e-13)
        assert out["a2"] == pytest.approx(5.8e-7 * 1.7e-33)

    def test_j_consumes_coef_itself(self):
        """j(Pj_x) scales its channel with coef; the wrapper must not double it."""
        out = lookup_function("j", [None], ["Pj_no2"], 3.7)
        assert out["channels"] == [{"name": "Pj_no2", "scale": 3.7}]

    def test_vbs_yield_consumes_coef_itself(self):
        out = lookup_function("vbs_yield", [None, None, None, None],
                              ["NUME", "DEN", "vbs_isop", "vbs_c1"], 5.4e-11)
        assert out["prefactor"] == 5.4e-11

    def test_coef_one_is_identity(self):
        out = lookup_function("ARR2", [1.2e-12, 300.0, None])
        assert out == {"cantera_type": "arrhenius", "A": 1.2e-12, "b": 0.0, "Ea": 300.0}


class TestCrimechLocals:
    def test_k47_is_usr23_body(self):
        """crimech/cri k47(TEMP,C_M): k0 = 3.0e-31*(300/T)^3.3*M, kinf = 1.5e-12,
        Fc = 0.6 fixed, N = 1 — byte-for-byte the usr23 (SO2+OH) body. Pinned
        numerically against the Fortran in crimech.def."""
        out = lookup_function("K47", [None, None])
        assert out["class"] == "wrf-troe-fc"
        assert out["low-A"] == 3.0e-31 and out["low-b"] == pytest.approx(-3.3)
        assert out["low-Ea"] == 0.0
        assert out["high-A"] == 1.5e-12 and out["high-b"] == 0.0
        assert out["Fc"] == 0.6 and out["N"] == 1.0
        T, M = 298.0, 2.46e19
        k0 = 3.0e-31 * (300.0 / T) ** 3.3 * M
        ki = 1.5e-12
        f12 = 10 ** (math.log10(0.6) / (1.0 + abs(math.log10(k0 / ki))))
        direct = k0 * ki * f12 / (k0 + ki)
        assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-12)


def test_kmt_iupac_explicit_fc_standard_n():
    """crimech/cri KMT_IUPAC(k0,n,kinf,m,Fc,T,C_M): explicit-Fc IUPAC falloff
    with the standard broadening exponent Nint = 0.75 - 1.27*log10(Fc)
    (Atkinson 2004, crimech.def #INLINE) — pinned against the Fortran body."""
    out = lookup_function("KMT_IUPAC", [8.6e-29, 3.1, 9.0e-12, 0.85, 0.48, None, None])
    assert out["class"] == "wrf-troe-fc"
    assert out["low-A"] == 8.6e-29 and out["low-b"] == pytest.approx(-3.1)
    assert out["high-A"] == 9.0e-12 and out["high-b"] == pytest.approx(-0.85)
    assert out["Fc"] == pytest.approx(0.48)
    assert out["N"] == pytest.approx(0.75 - 1.27 * math.log10(0.48))
    T, M = 298.0, 2.46e19
    k0_t = 8.6e-29 * (300.0 / T) ** 3.1 * M
    kinf_t = 9.0e-12 * (300.0 / T) ** 0.85
    kr = k0_t / kinf_t
    nint = 0.75 - 1.27 * math.log10(0.48)
    f_exp = 0.48 ** (1.0 / (1.0 + (math.log10(kr) / nint) ** 2))
    direct = k0_t / (1.0 + kr) * f_exp
    assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-12)

def test_kmt_iupac_coef_fold_keeps_pr_invariant():
    """The 0.364/0.636* KMT_IUPAC C2H2+OH rows fold the prefix into BOTH limits:
    Pr is invariant so the falloff shape is untouched."""
    out = lookup_function("KMT_IUPAC", [5.0e-30, 1.5, 1.0e-12, 0.0, 0.37, None, None],
                          coef=0.364)
    assert out["low-A"] == pytest.approx(5.0e-30 * 0.364)
    assert out["high-A"] == pytest.approx(1.0e-12 * 0.364)
    assert out["Fc"] == pytest.approx(0.37)


def test_kmt_oh_no_temperature_dependent_fc():
    """crimech/cri KMT_OH_NO(TEMP,C_M): hardcoded OH+NO[+M] falloff with the
    temperature-dependent broadening Fc = exp(-T/1420), encoded as the native
    Cantera Troe F_cent = (1-A)exp(-T/T3)+A exp(-T/T1)+exp(-T2/T) at A=0,
    T3=1420, T1=T2=1e30 — pinned against the crimech.def Fortran body."""
    out = lookup_function("KMT_OH_NO", [None, None])
    assert out["cantera_type"] == "falloff"
    assert out["low"] == {"A": 7.4e-31, "b": -2.4, "Ea": 0.0}
    assert out["high"] == {"A": 3.3e-11, "b": -0.3, "Ea": 0.0}
    assert out["Troe"]["A"] == 0.0 and out["Troe"]["T3"] == pytest.approx(1420.0)
    assert out["Troe"]["T1"] == 1e30 and out["Troe"]["T2"] == 1e30
    T = 298.0
    troe = out["Troe"]
    fcent = ((1 - troe["A"]) * math.exp(-T / troe["T3"])
             + troe["A"] * math.exp(-T / troe["T1"])
             + math.exp(-troe["T2"] / T))
    assert fcent == pytest.approx(math.exp(-T / 1420.0), rel=1e-15)
    k0_t = 7.4e-31 * (300.0 / T) ** 2.4 * 2.46e19
    kinf_t = 3.3e-11 * (300.0 / T) ** 0.3
    kr = k0_t / kinf_t
    nint = 0.75 - 1.27 * math.log10(fcent)
    f_exp = fcent ** (1.0 / (1.0 + (math.log10(kr) / nint) ** 2))
    direct = k0_t / (1.0 + kr) * f_exp
    native = kinf_t * (kr / (1 + kr)) * fcent ** (1.0 / (1.0 + (math.log10(kr) / nint) ** 2))
    assert native == pytest.approx(direct, rel=1e-12)


def test_iupac_ch3sch3_lindemann_exact():
    """crimech/cri iupac_ch3sch3(a2,b2,a3,b3,C_M*0.2,T): DMS+OH IUPAC form
    k = ARR2(a2,b2,T)*x/(1+x) with x = ARR2(a3,b3,T)*0.2*M (crimech.def
    #INLINE) — algebraically kinf*Pr/(1+Pr) with kinf = ARR2(a2,b2,T):
    an exact Lindemann falloff with the 0.2 O2 fraction folded into k0."""
    out = lookup_function("iupac_ch3sch3",
                          [9.5e-39, 5270.0, 7.5e-29, 5610.0, None, None])
    assert out["cantera_type"] == "falloff"
    assert "Troe" not in out  # Lindemann: no broadening factor
    assert out["low"]["A"] == pytest.approx(7.5e-29 * 0.2)
    assert out["low"]["Ea"] == pytest.approx(5610.0)
    assert out["high"]["A"] == pytest.approx(9.5e-39)
    assert out["high"]["Ea"] == pytest.approx(5270.0)
    T, M = 298.0, 2.46e19
    k1 = 9.5e-39 * math.exp(-5270.0 / T)
    k2 = 7.5e-29 * math.exp(-5610.0 / T)
    x = k2 * 0.2 * M
    direct = k1 * x / (1.0 + x)
    pr = (k2 * 0.2) * M  # * exp terms carried in A/Ea below
    k0_t = (7.5e-29 * 0.2) * math.exp(-5610.0 / T) * M
    kinf_t = 9.5e-39 * math.exp(-5270.0 / T)
    native = kinf_t * (k0_t / kinf_t) / (1.0 + k0_t / kinf_t)
    assert native == pytest.approx(direct, rel=1e-12)
    assert pr > 0


def test_t1_mozcart_aliases_match_shared_bodies():
    """t1_mozcart's CESM-renamed locals carry byte-identical bodies to the
    registered shared laws (the def comments say so explicitly):
    usr_CO_OH_a==usr8, usr_DMS_OH==usr24, usr_SO2_OH==usr23,
    usr_HNO3_OH==usr5, usr_HO2_HO2==usr9."""
    pairs = [("USR_CO_OH_A", "usr8", [None, None]),
             ("USR_DMS_OH", "usr24", [None, None]),
             ("USR_SO2_OH", "usr23", [None, None]),
             ("USR_HNO3_OH", "usr5", [None, None]),
             ("USR_HO2_HO2", "usr9", [None, None, None])]
    for alias, base, args in pairs:
        assert lookup_function(alias, list(args)) == lookup_function(base, list(args))


def test_t1_mozcart_o_formation_arrhenius_forms():
    """usr_O_O2 = 6.0e-34*(T/300)^-2.4 (O+O2+M third-body k; the row's explicit
    M reactant keeps it order-3) and usr_O_O_M = 2.76e-34*exp(+720/T)."""
    out = lookup_function("USR_O_O2", [None])
    assert out["A"] == pytest.approx(6.0e-34 * 300.0 ** 2.4)
    assert out["b"] == -2.4 and out["Ea"] == 0.0
    assert lookup_function("USR_O_O_M", [None]) == {
        "cantera_type": "arrhenius", "A": 2.76e-34, "b": 0.0, "Ea": -720.0}


def test_t1_mozcart_acetone_oh_two_channels():
    """usr_CH3COCH3_OH(T) = 3.82e-11*exp(-2000/T) + 1.33e-13: a sum of two
    Arrhenius terms splits into two mass-action-equivalent channel rows (the
    same protocol as racm's split CO+OH sum)."""
    out = lookup_function("USR_CH3COCH3_OH", [None])
    assert isinstance(out, list) and len(out) == 2
    assert out[0] == {"cantera_type": "arrhenius", "A": 3.82e-11,
                      "b": 0.0, "Ea": 2000.0}
    assert out[1] == {"cantera_type": "arrhenius", "A": 1.33e-13,
                      "b": 0.0, "Ea": 0.0}


def test_t1_mozcart_cesium_m_rows_cancel_to_troee():
    """The CESM *_M thermal-decomposition rows divide TROEE by [M] because the
    row lists M; after the preprocess strips the M reactant the net law is the
    plain TROEE — pin the absorbed-A limits against the direct Fortran
    evaluation for HO2NO2_M and the siblings' limit values."""
    out = lookup_function("USR_HO2NO2_M", [None, None])
    assert out["class"] == "wrf-troe-fc"
    assert out["low-A"] == pytest.approx(1.8e-31 * 4.76e26)
    assert out["high-A"] == pytest.approx(4.7e-12 * 4.76e26)
    A, B = 4.76e26, 10900.0
    T, M = 298.0, 2.46e19
    k0 = 1.8e-31 * (300.0 / T) ** 3.2 * M
    kinf = 4.7e-12 * (300.0 / T) ** 1.4
    pr = k0 / kinf
    direct = (A * math.exp(-B / T) * kinf * (pr / (1 + pr))
              * 0.6 ** (1 / (1 + math.log10(pr) ** 2)))
    assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-12)
    for name, la, lb, lea, ha in [
            ("USR_PAN_M", 8.5e-29 * 1.111e28, -6.5, 14000.0, 1.1e-11 * 1.111e28),
            ("USR_PBZNIT_M", 9.7e-29 * 1.111e28, -5.6, 14000.0, 9.3e-12 * 1.111e28),
            ("USR_N2O5_M", 2.2e-30 * 3.333e26, -4.4, 10900.0, 1.4e-12 * 3.333e26)]:
        out = lookup_function(name, [None, None])
        assert out["low-A"] == pytest.approx(la) and out["low-b"] == lb
        assert out["low-Ea"] == lea and out["high-A"] == pytest.approx(ha)
        assert out["Fc"] == 0.6


def test_t1_mozcart_mco3_mpan_arrhenius_inverse_t():
    """usr_MCO3_NO2 = 1.1e-11*300/(T*C_M) and usr_MPAN_M =
    1.2221e17*300*exp(-14000/T)/(T*C_M): after M cancellation both are pure
    T^-1 Arrhenius forms (b = -1)."""
    out = lookup_function("USR_MCO3_NO2", [None, None])
    assert out == {"cantera_type": "arrhenius",
                   "A": pytest.approx(1.1e-11 * 300.0), "b": -1.0, "Ea": 0.0}
    out = lookup_function("USR_MPAN_M", [None, None])
    assert out["A"] == pytest.approx(1.2221e17 * 300.0)
    assert out["b"] == -1.0 and out["Ea"] == 14000.0


def test_t1_mozcart_aer_uptake_placeholders():
    """The 12 t1_mozcart usr_*_aer first-order uptake rates sum over the host
    aerosol size distribution (aero_srf_area(:)/aero_diam(:) arrays with no
    KPP-visible value) — registered as documented k = 0.0 placeholders on the
    RTDAT_AE_SO2/RC_N2O5 protocol; a driver supplies real values as scenario
    inputs where aerosol uptake matters."""
    three_arg = ("USR_HO2_AER", "USR_N2O5_AER", "USR_NO2_AER", "USR_NO3_AER",
                 "USR_HONITR_AER", "USR_ISOPNIT_AER", "USR_NC4CH2OH_AER",
                 "USR_NC4CHO_AER", "USR_NTERPOOH_AER", "USR_ONITR_AER",
                 "USR_TERPNIT_AER")
    for name in three_arg:
        assert lookup_function(name, [None, None, None]) == {
            "cantera_type": "arrhenius", "A": 0.0, "b": 0.0, "Ea": 0.0}
    assert lookup_function("USR_GLYOXAL_AER", [None, None]) == {
        "cantera_type": "arrhenius", "A": 0.0, "b": 0.0, "Ea": 0.0}
    with pytest.raises(ValueError):
        lookup_function("USR_HO2_AER", [None])  # arity enforced


# ---------------------------------------------------------------------------
# racm_soa_vbs / racm_soa_vbs_het locals
# ---------------------------------------------------------------------------

def test_k268_fixed_fc_troe():
    """k268(TEMP,C_M): NO2+CL=CLNO2 (racm_soa_vbs_het.def {266:239}, #INLINE) —
    fixed-Fc Troe, k00 = 1.8e-31*(T/300)^-2*M, k11 = 1.0e-10*(T/300)^-1,
    Fc = 0.6, N = 1. NOTE the (T/300)^n signs: the Fortran writes
    (TEMP/300)**(-2)/(-1), so the low limit GROWS as T falls — both exponents
    are NEGATIVE b in the canonical (T/300)^b form (unlike the JPL (300/T)^n
    habit where the same JPL values would be +n)."""
    out = lookup_function("k268", [None, None])
    assert out["class"] == "wrf-troe-fc"
    assert out["low-A"] == 1.8e-31 and out["low-b"] == pytest.approx(-2.0)
    assert out["low-Ea"] == 0.0
    assert out["high-A"] == 1.0e-10 and out["high-b"] == pytest.approx(-1.0)
    assert out["high-Ea"] == 0.0
    assert out["Fc"] == 0.6 and out["N"] == 1.0
    T, M = 298.0, 2.46e19
    k00 = 1.8e-31 * (T / 300.0) ** (-2.0) * M
    k11 = 1.0e-10 * (T / 300.0) ** (-1.0)
    pr = k00 / k11
    direct = k11 * (pr / (1 + pr)) * 0.6 ** (1 / (1 + math.log10(pr) ** 2))
    assert troe_k(out, T, M) == pytest.approx(direct, rel=1e-12)
    assert direct == pytest.approx(3.585450e-12, rel=1e-6)     # hand anchor, 298 K
    T2 = 260.0
    k00b = 1.8e-31 * (T2 / 300.0) ** (-2.0) * M
    k11b = 1.0e-10 * (T2 / 300.0) ** (-1.0)
    prb = k00b / k11b
    assert troe_k(out, T2, M) == pytest.approx(
        k11b * (prb / (1 + prb)) * 0.6 ** (1 / (1 + math.log10(prb) ** 2)), rel=1e-12)


def test_k45_k50_are_usr5_body_aliases():
    """racm_soa_vbs k45 ({045:022} HO+HNO3=NO3+H2O) and its racm_soa_vbs_het
    twin k50 ({049:022}) carry a byte-identical copy of the mozart usr5 body:
    k0 = 2.4e-14*e^{+460/T} + Lindemann(k0 = 6.5e-34*e^{+1335/T}*M,
    kinf = 2.7e-17*e^{+2199/T}) -> the wrf-ep2 custom-rate (same alias protocol
    as USR_HNO3_OH). Pinned numerically against the Fortran body."""
    for name in ("k45", "k50"):
        assert lookup_function(name, [None, None]) == lookup_function("usr5", [None, None])
    out = lookup_function("k45", [None, None])
    assert out == {"cantera_type": "custom-rate", "class": "wrf-ep2",
                   "a0": 2.4e-14, "c0": -460.0,
                   "a2": 2.7e-17, "c2": -2199.0,
                   "a3": 6.5e-34, "c3": -1335.0}
    T, M = 298.0, 2.46e19
    k0 = 2.4e-14 * math.exp(460.0 / T)
    k2 = 2.7e-17 * math.exp(2199.0 / T)
    k3 = 6.5e-34 * math.exp(1335.0 / T) * M
    direct = k0 + k3 / (1 + k3 / k2)
    assert direct == pytest.approx(1.543314e-13, rel=1e-6)     # hand anchor, 298 K
    # EP2 param form: a0*e^{-c0/T} + a3*M/(1 + a3*M/(a2*e^{-c2/T}))
    got = (out["a0"] * math.exp(-out["c0"] / T)
           + out["a3"] * M / (1 + out["a3"] * M / (out["a2"] * math.exp(-out["c2"] / T))))
    assert got == pytest.approx(direct, rel=1e-12)


def _chem_act_k(p, T, M):
    """Evaluate a wrf-chem-act param dict: kinf*Pr/(1+Pr)*F(Pr)
    + kact/(1+Pr_a)*F(Pr_a), Pr = k0*(300/T)^n0*M/(kinf*(300/T)^ninf),
    Pr_a = kact*(300/T)^nact*M/(kinf_act*(300/T)^ninf_act)."""
    zt = 300.0 / T
    k0 = p["k0"] * zt ** p["n0"] * M
    kinf = p["kinf"] * zt ** p["ninf"]
    pr = k0 / kinf
    f = p["Fc"] ** (1 / (1 + (math.log10(pr) / p["N"]) ** 2))
    troe = kinf * (pr / (1 + pr)) * f
    kact = p["kact"] * zt ** p["nact"]
    kia = p["kinf_act"] * zt ** p["ninf_act"]
    pra = kact * M / kia
    fa = p["Fc"] ** (1 / (1 + (math.log10(pra) / p["N"]) ** 2))
    return troe + kact / (1 + pra) * fa


def test_k57_k63_chemical_activation():
    """racm_soa_vbs k57 ({057:034} CO+HO=HO2+CO2) == racm_soa_vbs_het k63
    ({061:034}), byte-identical bodies: fixed-Fc=0.6/N=1 Troe falloff PLUS a
    chemical-activation limb. NOTE the activation numerator carries NO *M —
    the Fortran divides kinf_act by C_M (k57cact = k0_T'/(1+k_ratio)*F with
    kinf_T' = 2.9e9*(300/T)^-6.1/C_M), so it is first-order at zero pressure
    and vanishes at high pressure (the task brief's kact(T)*M form would be
    off by a factor [M]; the source wins). New 'wrf-chem-act' custom-rate."""
    out = lookup_function("k57", [None, None])
    assert out == lookup_function("k63", [None, None])
    assert out["class"] == "wrf-chem-act"
    assert out["k0"] == 5.9e-33 and out["n0"] == pytest.approx(1.4)
    assert out["kinf"] == 1.1e-12 and out["ninf"] == pytest.approx(-1.3)
    assert out["Fc"] == 0.6 and out["N"] == 1.0
    assert out["kact"] == 1.5e-13 and out["nact"] == pytest.approx(-0.6)
    assert out["kinf_act"] == 2.9e9 and out["ninf_act"] == pytest.approx(-6.1)

    # direct Fortran transcription (k57 in racm_soa_vbs.def)
    def direct(T, M):
        zt = 300.0 / T
        k0 = 5.9e-33 * zt ** 1.4 * M
        kinf = 1.1e-12 * zt ** (-1.3)
        pr = k0 / kinf
        troe = k0 / (1 + pr) * 0.6 ** (1 / (1 + math.log10(pr) ** 2))
        ka = 1.5e-13 * zt ** (-0.6)
        kia = 2.9e9 * zt ** (-6.1) / M
        pra = ka / kia
        cact = ka / (1 + pra) * 0.6 ** (1 / (1 + math.log10(pra) ** 2))
        return troe + cact

    for T, M in ((298.0, 2.46e19), (298.0, 1.0e16), (260.0, 2.46e19)):
        assert _chem_act_k(out, T, M) == pytest.approx(direct(T, M), rel=1e-12)
    assert direct(298.0, 2.46e19) == pytest.approx(2.378375e-13, rel=1e-6)  # hand anchor
    assert direct(298.0, 1.0e16) == pytest.approx(1.475761e-13, rel=1e-6)   # hand anchor


def test_k57_coef_fold_exact():
    """A callsite prefactor (none today) must fold into all four A-params:
    Pr and Pr_act stay invariant and both limb numerators scale linearly."""
    base = lookup_function("k57", [None, None])
    scaled = lookup_function("k57", [None, None], coef=0.21)
    for key in ("k0", "kinf", "kact", "kinf_act"):
        assert scaled[key] == pytest.approx(base[key] * 0.21)
    for key in ("n0", "ninf", "nact", "ninf_act", "Fc", "N"):
        assert scaled[key] == base[key]
    T, M = 298.0, 2.46e19
    assert _chem_act_k(scaled, T, M) == pytest.approx(0.21 * _chem_act_k(base, T, M),
                                                      rel=1e-12)
