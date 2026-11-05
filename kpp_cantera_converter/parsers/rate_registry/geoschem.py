"""GEOS-Chem specific rate function entries for the rate registry.

29 of the 32 gas-phase extractors live here (the mechanism-agnostic ``GCARR_*``
templates stay in ``base.py``; ``ARRPLUS_*`` are defined here because their
multi-channel shape is GEOS-Chem-specific).  Every custom rate maps onto a
consolidated 6-class taxonomy:

============ ================= ===================================================
class        source functions                                                 rxn
============ ================= ===================================================
gc-troe-branch GC_NIT/GC_ALK,    95  (54 branch + 41 plain ex-falloff)
              GC_RO2NO_A2/B2_aca,
              GCJPLPR_aa/aba/abab/abcabc,
              GC_PAN_abab/acac
gc-jpl        GCJPLEQ_acabab,    13  (9 eq + 4 ac)
              GCJPLAC_ababac
gc-rational-M GC_EPO_a,          14  (12 + 1 + 1)
              GC_GLYXNO3_ac,
              GC_DMSOH_acac
gc-arr-mobius GC_ISO1/GC_ISO2,   10  (4 + 2 + 2 + 2)
              GC_TBRANCH_1_acac,
              GC_GLYCOH_A/B_a,
              GC_HACOH_A/B_ac
gc-ho2ho2     GC_HO2HO2_acac     1
gc-tunneling-plus TUNPLUS_abcde  2
============ ================= ===================================================

``GC_RO2HO2_aca`` folds to native Arrhenius (constant carbon-dependence
factor), joining ``GC_RO2NO_A1/B1_ac``.

The parameter schemas are documented in ``parsers/rate_registry/CLAUDE.md``
("Consolidated custom-rate schema") — that section is the contract for the
Julia port.  Units are CGS (cm, molec, s) with Ea in Kelvin (KPP R=1).

Ground truth: ``origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90``.
"""

import math

from .base import ExactFloat, GCRateFunction, REGISTRY, _custom_rate

# ---------------------------------------------------------------------------
# Shared constants (values verbatim from fullchem_RateLawFuncs.F90)
# ---------------------------------------------------------------------------

_O2_FRACTION = 0.2095        # GC_DMSOH / GC_GLYXNO3: O2 mixing ratio of air
_GLYXNO3_O2 = 3.5e18         # GC_GLYXNO3: O2-independent scale [molec/cm3]
_HO2HO2_H2O_A = 1.4e-21      # GC_HO2HO2: H2O enhancement prefactor
_HO2HO2_H2O_C = 2200.0       # GC_HO2HO2: H2O enhancement exponent [K]
_RO2HO2_CARBON = 0.245       # GC_RO2HO2: carbon-dependence coefficient
_ISO_EPS = 1.0e8             # GC_ISO1/2: tunneling exponent [K^3]
_GLYCOH_X = 11.0729          # GC_GLYCOH: branching amplitude
_GLYCOH_TC = 73.0            # GC_GLYCOH: branching temperature [K]
_HACOH_X = 23.7              # GC_HACOH: branching amplitude
_HACOH_TC = 60.0             # GC_HACOH: branching temperature [K]
_FYRNO3_C1 = 3.0e-4          # GC_RO2NO_A1: methyl-nitrate yield (Flocke 1998)
_ONE_MINUS_FYRNO3_C1 = 1.0 - _FYRNO3_C1

# ---------------------------------------------------------------------------
# Arrhenius-limit / Troe1 conventions (mirror julia_runner/src/WRF_Chem/laws.jl WRF_Chem_ArrLimit
# and WRF_Chem_TroeFc so the Julia port can reuse the same evaluators):
#
#   limit(T)  = A * (T/Tref)^b * exp(-Ea/T)          Tref = 300 unless given
#   Pr        = low(T) * [M] / high(T)
#   Troe1     = high(T) * Pr/(1+Pr) * Fc^(1/(1+(log10(Pr)/N)^2))
#
# The Fortran (300/T)^n factors become b = -n with A kept as the 300 K value
# (no 300^n folding); exp(c/T) becomes Ea = -c.  N is explicit: the GEOS-Chem
# GCJPLPR_*/GCJPLAC/GCJPLEQ bodies hardwire N = 1 (fexp = 1/(1+log10(Pr)^2)),
# while GC_PAN_* use the classic Troe broadening exponent
# nc = 0.75 - 1.27*log10(cf).
# ---------------------------------------------------------------------------


def _troe_n_classic(fc: float) -> float:
    """GC_PAN_* broadening exponent: nc = 0.75 - 1.27*log10(Fc)."""
    return 0.75 - 1.27 * math.log10(fc)


def _troe_core(low, high, fc, n) -> dict:
    """Troe1 parameter block (low/high are (A, b, Ea[, Tref]) tuples)."""
    d = {
        "low-A": low[0], "low-b": low[1], "low-Ea": low[2],
        "high-A": high[0], "high-b": high[1], "high-Ea": high[2],
        "Fc": fc, "N": n,
    }
    if len(low) > 3:
        d["low-Tref"] = low[3]
    if len(high) > 3:
        d["high-Tref"] = high[3]
    return d


def _exact_scalars(d: dict) -> dict:
    """Wrap top-level float params in ExactFloat (full-precision YAML emission).

    List params (the gc-rational-M slots) pass through verbatim, and string
    keys (mode/family/branch/clamp) are untouched.
    """
    return {k: (ExactFloat(v) if type(v) is float else v) for k, v in d.items()}


def _gc_troe_branch(mode: str, family: str, low, high, fc, n, **extra) -> dict:
    """gc-troe-branch builder.

    plain mode:  k = Troe1(low, high, Fc, N)
    branch mode: k = clamp(k_arr(T) * S/(K + D), 0)  with  K = Troe1(...),
                 S selected by ``branch`` in {"K", "D"}.
    """
    d = {
        "cantera_type": "custom-rate",
        "class": "gc-troe-branch",
        "mode": mode,
        "family": family,
    }
    d.update(_troe_core(low, high, fc, n))
    d.update(extra)
    return _exact_scalars(d)


# ---------------------------------------------------------------------------
# Native-Arrhenius promoted extractors (constant yield / carbon factors)
# ---------------------------------------------------------------------------

def _extract_ro2no_a1_ac(args: list[float]) -> dict:
    """GC_RO2NO_A1_ac(a0, c0): k = a0*exp(c0/T)*FYRNO3_C1."""
    a0, c0 = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a0 * _FYRNO3_C1, "b": 0.0, "Ea": -c0}


def _extract_ro2no_b1_ac(args: list[float]) -> dict:
    """GC_RO2NO_B1_ac(a0, c0): k = a0*exp(c0/T)*(1-FYRNO3_C1)."""
    a0, c0 = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a0 * _ONE_MINUS_FYRNO3_C1, "b": 0.0, "Ea": -c0}


def _extract_ro2ho2_aca(args: list[float]) -> dict:
    """GC_RO2HO2_aca(a0, c0, a1): k = a0*exp(c0/T)*(1-exp(-0.245*a1)).

    The carbon-dependence factor is a T-independent constant, so the law folds
    into plain Arrhenius exactly (same convention as GC_RO2NO_A1/B1_ac).
    """
    a0, c0, a1 = args[0], args[1], args[2]
    return {
        "cantera_type": "arrhenius",
        "A": a0 * (1.0 - math.exp(-_RO2HO2_CARBON * a1)),
        "b": 0.0,
        "Ea": -c0,
    }


# ---------------------------------------------------------------------------
# Multi-channel Arrhenius extractors (return list[dict])
# ---------------------------------------------------------------------------

def _extract_arrplus_ade(args: list[float]) -> list[dict]:
    a0, d0, e0 = args[0], args[1], args[2]
    ch = [
        {"cantera_type": "arrhenius", "A": a0 * d0, "b": 0.0, "Ea": 0.0},
        {"cantera_type": "arrhenius", "A": a0 * e0, "b": 1.0, "Ea": 0.0},
    ]
    for c in ch:
        if c["A"] < 0:
            c["negative-A"] = True
    return ch


def _extract_arrplus_abde(args: list[float]) -> list[dict]:
    a0, b0, d0, e0 = args[0], args[1], args[2], args[3]
    ch = [
        {"cantera_type": "arrhenius", "A": a0 * d0, "b": 0.0, "Ea": b0},
        {"cantera_type": "arrhenius", "A": a0 * e0, "b": 1.0, "Ea": b0},
    ]
    for c in ch:
        if c["A"] < 0:
            c["negative-A"] = True
    return ch


# ---------------------------------------------------------------------------
# gc-troe-branch — plain mode (ex Cantera simplified-Troe falloff rows)
# ---------------------------------------------------------------------------
# Re-typed from falloff: the rows previously relied on Cantera's Troe
# broadening factor with its internal N = 0.75-1.27*log10(Fc) substitution and
# F_cent reconstruction from (A, T3, T1, T2); the explicit-N Troe1 core below
# reproduces the Fortran bodies exactly.  [M] is the bath-gas (air) number
# density supplied by the runtime — no explicit M appears in the equation,
# mirroring wrf-troe-fc.

def _extract_gcjplpr_aa(args: list[float]) -> dict:
    """GCJPLPR_aa(a1, a2, fv): k0 = a1*[M], k_inf = a2, N = 1."""
    a1, a2, fv = args[0], args[1], args[2]
    return _gc_troe_branch("plain", "GCJPLPR_aa", (a1, 0.0, 0.0), (a2, 0.0, 0.0), fv, 1.0)


def _extract_gcjplpr_aba(args: list[float]) -> dict:
    """GCJPLPR_aba(a1, b1, a2, fv): k0 = a1*(300/T)^b1*[M], k_inf = a2."""
    a1, b1, a2, fv = args[0], args[1], args[2], args[3]
    return _gc_troe_branch("plain", "GCJPLPR_aba", (a1, -b1, 0.0), (a2, 0.0, 0.0), fv, 1.0)


def _extract_gcjplpr_abab(args: list[float]) -> dict:
    """GCJPLPR_abab(a1, b1, a2, b2, fv): k0 = a1*(300/T)^b1*[M],
    k_inf = a2*(300/T)^b2."""
    a1, b1, a2, b2, fv = args[:5]
    return _gc_troe_branch("plain", "GCJPLPR_abab",
                           (a1, -b1, 0.0), (a2, -b2, 0.0), fv, 1.0)


def _extract_gcjplpr_abcabc(args: list[float]) -> dict:
    """GCJPLPR_abcabc(a1,b1,c1,a2,b2,c2,fv): limits additionally carry
    exp(c/T), i.e. Ea = -c."""
    a1, b1, c1, a2, b2, c2, fv = args[:7]
    return _gc_troe_branch("plain", "GCJPLPR_abcabc",
                           (a1, -b1, -c1), (a2, -b2, -c2), fv, 1.0)


def _extract_gc_pan_abab(args: list[float]) -> dict:
    """GC_PAN_abab(a0,b0,a1,b1,cf): k0 = a0*exp(b0/T)*[M], k_inf = a1*exp(b1/T);
    N = 0.75-1.27*log10(cf) (classic broadening exponent, per the Fortran)."""
    a0, b0, a1, b1, cf = args[:5]
    return _gc_troe_branch("plain", "GC_PAN_abab",
                           (a0, 0.0, -b0), (a1, 0.0, -b1), cf, _troe_n_classic(cf))


def _extract_gc_pan_acac(args: list[float]) -> dict:
    """GC_PAN_acac(a0,c0,a1,c1,cf): k0 = a0*(T/300)^c0*[M],
    k_inf = a1*(T/300)^c1; N = 0.75-1.27*log10(cf)."""
    a0, c0, a1, c1, cf = args[:5]
    return _gc_troe_branch("plain", "GC_PAN_acac",
                           (a0, c0, 0.0), (a1, c1, 0.0), cf, _troe_n_classic(cf))


# ---------------------------------------------------------------------------
# gc-troe-branch — branch mode (GC_NIT/GC_ALK, GC_RO2NO_A2/B2_aca)
# ---------------------------------------------------------------------------
# K = Troe1(low, high, Fc, N) with the family's fixed low/high limits;
# k = k_arr(T) * S/(K+D), S in {K, D}; optional final max(., 0) clamp.

# GC_NIT/GC_ALK Troe core (fixed):
#   low  = 2e-22*exp(n)*[M]                          (the n argument)
#   high = 0.43*(T/298)^(-8)                          -> Tref = 298
#   Fc = 0.41, N = 1
_NITALK_HIGH_A = 0.43
_NITALK_HIGH_B = -8.0
_NITALK_HIGH_TREF = 298.0
_NITALK_LOW_A0 = 2.0e-22
_NITALK_FC = 0.41

# GC_RO2NO_A2/B2_aca Troe core (fixed):
#   low  = 1.94e-22*exp(0.97*a1)*[M],  high = 0.826*(300/T)^8.1, Fc = 0.411
_RO2NO_LOW_A0 = 1.94e-22
_RO2NO_LOW_N = 0.97
_RO2NO_HIGH = (0.826, -8.1, 0.0)
_RO2NO_FC = 0.411


def _extract_gc_nit(args: list[float]) -> dict:
    """GC_NIT(a0, b0, c0, n, x0, y0):
    k = MAX(a0*(x0-T*y0)*exp(b0/T) * K/(K+c0), 0), K = Troe1 (nit channel)."""
    a0, b0, c0, n, x0, y0 = args[:6]
    return _gc_troe_branch(
        "branch", "GC_NIT",
        (_NITALK_LOW_A0 * math.exp(n), 0.0, 0.0),
        (_NITALK_HIGH_A, _NITALK_HIGH_B, 0.0, _NITALK_HIGH_TREF),
        _NITALK_FC, 1.0,
        branch="K", D=c0,
        **{"arr-A": a0, "arr-c": b0, "arr-x0": x0, "arr-y0": y0, "clamp": "max0"},
    )


def _extract_gc_alk(args: list[float]) -> dict:
    """GC_ALK(a0, b0, c0, n, x0, y0): alk companion channel of GC_NIT —
    k = MAX(a0*(x0-T*y0)*exp(b0/T) * c0/(K+c0), 0)."""
    a0, b0, c0, n, x0, y0 = args[:6]
    return _gc_troe_branch(
        "branch", "GC_ALK",
        (_NITALK_LOW_A0 * math.exp(n), 0.0, 0.0),
        (_NITALK_HIGH_A, _NITALK_HIGH_B, 0.0, _NITALK_HIGH_TREF),
        _NITALK_FC, 1.0,
        branch="D", D=c0,
        **{"arr-A": a0, "arr-c": b0, "arr-x0": x0, "arr-y0": y0, "clamp": "max0"},
    )


def _extract_gc_ro2no_a2(args: list[float]) -> dict:
    """GC_RO2NO_A2_aca(a0, c0, a1): nitrate channel —
    k = a0*exp(c0/T) * K/(K+1), K = Troe1(low, high, 0.411, N=1)."""
    a0, c0, a1 = args[0], args[1], args[2]
    return _gc_troe_branch(
        "branch", "GC_RO2NO_A2_aca",
        (_RO2NO_LOW_A0 * math.exp(_RO2NO_LOW_N * a1), 0.0, 0.0),
        _RO2NO_HIGH, _RO2NO_FC, 1.0,
        branch="K", D=1.0,
        **{"arr-A": a0, "arr-c": c0},
    )


def _extract_gc_ro2no_b2(args: list[float]) -> dict:
    """GC_RO2NO_B2_aca(a0, c0, a1): HO2+NO2 companion channel —
    k = a0*exp(c0/T) * 1/(K+1)."""
    a0, c0, a1 = args[0], args[1], args[2]
    return _gc_troe_branch(
        "branch", "GC_RO2NO_B2_aca",
        (_RO2NO_LOW_A0 * math.exp(_RO2NO_LOW_N * a1), 0.0, 0.0),
        _RO2NO_HIGH, _RO2NO_FC, 1.0,
        branch="D", D=1.0,
        **{"arr-A": a0, "arr-c": c0},
    )


# ---------------------------------------------------------------------------
# gc-jpl (two modes)
# ---------------------------------------------------------------------------

def _gc_jpl(mode: str, family: str, low, high, fv, **extra) -> dict:
    d = {
        "cantera_type": "custom-rate",
        "class": "gc-jpl",
        "mode": mode,
        "family": family,
    }
    d.update(_troe_core(low, high, fv, 1.0))  # N = 1 in both JPL modes
    d.update(extra)
    return _exact_scalars(d)


def _extract_gcjpleq(args: list[float]) -> dict:
    """GCJPLEQ_acabab(a0, c0, a1, b1, a2, b2, fv):
    k = Troe1(a1*(300/T)^b1*[M], a2*(300/T)^b2, fv, N=1) / (a0*exp(c0/T))."""
    a0, c0, a1, b1, a2, b2, fv = args[:7]
    return _gc_jpl("eq", "GCJPLEQ_acabab", (a1, -b1, 0.0), (a2, -b2, 0.0), fv,
                   **{"back-A": a0, "back-c": c0})


def _extract_gcjplac(args: list[float]) -> dict:
    """GCJPLAC_ababac(a1, b1, a2, b2, a3, c3, fv):
    k = a3*exp(c3/T) * (1 - Troe1(...)/k_high(T))."""
    a1, b1, a2, b2, a3, c3, fv = args[:7]
    return _gc_jpl("ac", "GCJPLAC_ababac", (a1, -b1, 0.0), (a2, -b2, 0.0), fv,
                   **{"act-A": a3, "act-c": c3})


# ---------------------------------------------------------------------------
# gc-rational-M
# ---------------------------------------------------------------------------

def _gc_rational_M(family: str, num0, num1, den0, den1) -> dict:  # noqa: N802
    """Rational-in-[M] builder; each slot is a list of (coeff, exponent) pairs.

    k = (sum_i num0_i*exp(num0c_i/T) + [M]*sum_i num1_i*exp(num1c_i/T))
      / (sum_i den0_i*exp(den0d_i/T) + [M]*sum_i den1_i*exp(den1d_i/T))
    """
    d = {"cantera_type": "custom-rate", "class": "gc-rational-M",
         "family": family}
    for key, terms in (("num0", num0), ("num1", num1), ("den0", den0), ("den1", den1)):
        if terms:
            d[key] = [t[0] for t in terms]
            d[key + ("c" if key.startswith("num") else "d")] = [t[1] for t in terms]
    return d


def _extract_gc_epo(args: list[float]) -> dict:
    """GC_EPO_a(a1, e1, m1): k = a1*exp(e1/T)/(1 + m1*[M])."""
    a1, e1, m1 = args[0], args[1], args[2]
    return _gc_rational_M("GC_EPO_a", [(a1, e1)], [], [(1.0, 0.0)], [(m1, 0.0)])


def _extract_gc_glyxno3(args: list[float]) -> dict:
    """GC_GLYXNO3_ac(a0, c0):
    k = a0*exp(c0/T)*(O2+3.5e18)/(2*O2+3.5e18), O2 = 0.2095*[M] —
    folded into the rational form (num/den both scaled by a0*exp(c0/T))."""
    a0, c0 = args[0], args[1]
    return _gc_rational_M(
        "GC_GLYXNO3_ac",
        [(a0 * _GLYXNO3_O2, c0)], [(_O2_FRACTION * a0, c0)],
        [(_GLYXNO3_O2, 0.0)], [(2.0 * _O2_FRACTION, 0.0)],
    )


def _extract_gc_dmsoh(args: list[float]) -> dict:
    """GC_DMSOH_acac(a0, c0, a1, c1):
    k = a0*exp(c0/T)*[M]*0.2095 / (1 + a1*exp(c1/T)*0.2095) —
    2-term zeroth-order denominator."""
    a0, c0, a1, c1 = args[:4]
    return _gc_rational_M(
        "GC_DMSOH_acac",
        [], [(_O2_FRACTION * a0, c0)],
        [(1.0, 0.0), (_O2_FRACTION * a1, c1)], [],
    )


# ---------------------------------------------------------------------------
# gc-arr-mobius
# ---------------------------------------------------------------------------

def _gc_arr_mobius(A, c, u0, u1, v0, v1, x_A, x_gamma, x_delta, x_eps,
                   family, **extra) -> dict:
    """k = A*exp(c/T) * clamp((u0+u1*X)/(v0+v1*X)),
    X = X-A*exp(X-gamma*T + X-delta/T + X-eps/T^3)."""
    d = {
        "cantera_type": "custom-rate",
        "class": "gc-arr-mobius",
        "family": family,
        "A": A, "c": c,
        "u0": u0, "u1": u1, "v0": v0, "v1": v1,
        "X-A": x_A, "X-gamma": x_gamma, "X-delta": x_delta, "X-eps": x_eps,
    }
    d.update(extra)
    return _exact_scalars(d)


def _iso_core(args):
    """Shared X core of GC_ISO1/GC_ISO2:
    k0 = d0*exp(e0/T)*exp(1e8/T^3), k1 = f0*exp(g0/T), X = k0/k1."""
    a0, b0, c0, d0, e0, f0, g0 = args[:7]
    return a0, b0, c0, d0 / f0, e0 - g0


def _extract_gc_iso1(args: list[float]) -> dict:
    """GC_ISO1(...): k = a0*exp(b0/T)*(1 + (1-c0)*X)/(1 + X)."""
    a0, b0, c0, x_a, x_delta = _iso_core(args)
    return _gc_arr_mobius(a0, b0, 1.0, 1.0 - c0, 1.0, 1.0,
                          x_a, 0.0, x_delta, _ISO_EPS,
                          "GC_ISO1", branch="1")


def _extract_gc_iso2(args: list[float]) -> dict:
    """GC_ISO2(...): k = a0*exp(b0/T)*c0*X/(1 + X)."""
    a0, b0, c0, x_a, x_delta = _iso_core(args)
    return _gc_arr_mobius(a0, b0, 0.0, c0, 1.0, 1.0,
                          x_a, 0.0, x_delta, _ISO_EPS,
                          "GC_ISO2", branch="2")


def _extract_gc_tbranch(args: list[float]) -> dict:
    """GC_TBRANCH_1_acac(a0, c0, a1, c1): k = a0*exp(c0/T)/(1 + a1*exp(c1/T)).

    X is the Fortran ``k1 = a1*EXP(c1/T)`` verbatim (``X-A = a1``); the
    denominator is ``1 + X`` (``v1 = 1``).  Do NOT also put a1 into ``v1`` —
    that squared it into ``1 + a1^2*exp(c1/T)`` and skewed the two MO2 + MO2
    channels by up to 91% (run-1 regression).
    """
    a0, c0, a1, c1 = args[:4]
    return _gc_arr_mobius(a0, c0, 1.0, 0.0, 1.0, 1.0,
                          a1, 0.0, c1, 0.0,
                          "GC_TBRANCH_1_acac")


def _extract_gc_glycoh_a(args: list[float]) -> dict:
    """GC_GLYCOH_A_a(a0): k = a0*MAX(1-11.0729*exp(-T/73), 0)."""
    return _gc_arr_mobius(args[0], 0.0, 1.0, -1.0, 1.0, 0.0,
                          _GLYCOH_X, -1.0 / _GLYCOH_TC, 0.0, 0.0,
                          "GC_GLYCOH_A_a", branch="A",
                          **{"clamp-num": "max0"})


def _extract_gc_glycoh_b(args: list[float]) -> dict:
    """GC_GLYCOH_B_a(a0): k = a0*(1-MAX(1-X, 0)) = a0*min(X, 1)."""
    return _gc_arr_mobius(args[0], 0.0, 0.0, 1.0, 1.0, 0.0,
                          _GLYCOH_X, -1.0 / _GLYCOH_TC, 0.0, 0.0,
                          "GC_GLYCOH_B_a", branch="B",
                          **{"clamp-num": "min1"})


def _extract_gc_hacoh_a(args: list[float]) -> dict:
    """GC_HACOH_A_ac(a0, c0): k = a0*exp(c0/T)*MAX(1-23.7*exp(-T/60), 0)."""
    return _gc_arr_mobius(args[0], args[1], 1.0, -1.0, 1.0, 0.0,
                          _HACOH_X, -1.0 / _HACOH_TC, 0.0, 0.0,
                          "GC_HACOH_A_ac", branch="A",
                          **{"clamp-num": "max0"})


def _extract_gc_hacoh_b(args: list[float]) -> dict:
    """GC_HACOH_B_ac(a0, c0): k = a0*exp(c0/T)*min(X, 1)."""
    return _gc_arr_mobius(args[0], args[1], 0.0, 1.0, 1.0, 0.0,
                          _HACOH_X, -1.0 / _HACOH_TC, 0.0, 0.0,
                          "GC_HACOH_B_ac", branch="B",
                          **{"clamp-num": "min1"})


# ---------------------------------------------------------------------------
# Unchanged classes (schema frozen; see CLAUDE.md)
# ---------------------------------------------------------------------------

def _extract_gc_ho2ho2(args):
    """GC_HO2HO2_acac(a0, c0, a1, c1):
    k = (a0*exp(c0/T) + a1*exp(c1/T)*[M]) * (1 + 1.4e-21*[H2O]*exp(2200/T)).

    [H2O] (molecules/cm3) is a species param read from the gas state
    (mole fraction x total number density); no explicit H2O in the equation.
    """
    return _custom_rate("gc-ho2ho2", ["a0", "c0", "a1", "c1"], args)


def _extract_tunplus(args):
    """TUNPLUS_abcde(a0, b0, c0, d0, e0):
    k = MAX(a0*(d0+T*e0)*exp(b0/T)*exp(c0/T^3), 0)."""
    return _custom_rate("gc-tunneling-plus", ["a0", "b0", "c0", "d0", "e0"], args)


def _extract_k_trop(args):
    """k_Trop(1..3): carbon-mechanism HEMCO host slots, not chemistry.

    The arrays are filled each step by carbon_ComputeRateConstants
    (carbon_Funcs.F90): k_Trop(1) = P(CO)|CH4 flux, k_Trop(2) = GC_OHCO()
    closed form, k_Trop(3) = P(CO)|NMVOC flux. Pure scenario inputs at
    runtime (default 0 -> structural zero), isomorphic to WRF's
    wrf-photolysis J-channel placeholders.
    """
    return {"cantera_type": "custom-rate", "class": "geoschem-host-rate",
            "slot": f"k_Trop({int(args[0])})"}


def _extract_k_strat(args):
    """k_Strat(1..3): carbon-mechanism stratospheric host slots (HEMCO
    loss-rate fields), same placeholder contract as k_Trop."""
    return {"cantera_type": "custom-rate", "class": "geoschem-host-rate",
            "slot": f"k_Strat({int(args[0])})"}


# ---------------------------------------------------------------------------
# Registration
# ---------------------------------------------------------------------------

def _register_geoschem_functions():
    # Native Arrhenius (5): yield folds + multi-channel
    REGISTRY["GC_RO2NO_A1_ac"] = GCRateFunction("GC_RO2NO_A1_ac", ["a0", "c0"], "arrhenius", extract_params=_extract_ro2no_a1_ac)
    REGISTRY["GC_RO2NO_B1_ac"] = GCRateFunction("GC_RO2NO_B1_ac", ["a0", "c0"], "arrhenius", extract_params=_extract_ro2no_b1_ac)
    REGISTRY["GC_RO2HO2_aca"] = GCRateFunction("GC_RO2HO2_aca", ["a0", "c0", "a1"], "arrhenius", extract_params=_extract_ro2ho2_aca)
    REGISTRY["ARRPLUS_ade"] = GCRateFunction("ARRPLUS_ade", ["a0", "d0", "e0"], "arrhenius", extract_params=_extract_arrplus_ade)
    REGISTRY["ARRPLUS_abde"] = GCRateFunction("ARRPLUS_abde", ["a0", "b0", "d0", "e0"], "arrhenius", extract_params=_extract_arrplus_abde)
    # gc-troe-branch, plain mode (6)
    REGISTRY["GCJPLPR_aa"] = GCRateFunction("GCJPLPR_aa", ["a1", "a2", "fv"], "custom-rate", extract_params=_extract_gcjplpr_aa)
    REGISTRY["GCJPLPR_aba"] = GCRateFunction("GCJPLPR_aba", ["a1", "b1", "a2", "fv"], "custom-rate", extract_params=_extract_gcjplpr_aba)
    REGISTRY["GCJPLPR_abab"] = GCRateFunction("GCJPLPR_abab", ["a1", "b1", "a2", "b2", "fv"], "custom-rate", extract_params=_extract_gcjplpr_abab)
    REGISTRY["GCJPLPR_abcabc"] = GCRateFunction("GCJPLPR_abcabc", ["a1", "b1", "c1", "a2", "b2", "c2", "fv"], "custom-rate", extract_params=_extract_gcjplpr_abcabc)
    REGISTRY["GC_PAN_abab"] = GCRateFunction("GC_PAN_abab", ["a0", "b0", "a1", "b1", "cf"], "custom-rate", extract_params=_extract_gc_pan_abab)
    REGISTRY["GC_PAN_acac"] = GCRateFunction("GC_PAN_acac", ["a0", "c0", "a1", "c1", "cf"], "custom-rate", extract_params=_extract_gc_pan_acac)
    # gc-troe-branch, branch mode (4)
    REGISTRY["GC_NIT"] = GCRateFunction("GC_NIT", ["a0", "b0", "c0", "n", "x0", "y0"], "custom-rate", extract_params=_extract_gc_nit)
    REGISTRY["GC_ALK"] = GCRateFunction("GC_ALK", ["a0", "b0", "c0", "n", "x0", "y0"], "custom-rate", extract_params=_extract_gc_alk)
    REGISTRY["GC_RO2NO_A2_aca"] = GCRateFunction("GC_RO2NO_A2_aca", ["a0", "c0", "a1"], "custom-rate", extract_params=_extract_gc_ro2no_a2)
    REGISTRY["GC_RO2NO_B2_aca"] = GCRateFunction("GC_RO2NO_B2_aca", ["a0", "c0", "a1"], "custom-rate", extract_params=_extract_gc_ro2no_b2)
    # gc-jpl (2)
    REGISTRY["GCJPLEQ_acabab"] = GCRateFunction("GCJPLEQ_acabab", ["a0", "c0", "a1", "b1", "a2", "b2", "fv"], "custom-rate", extract_params=_extract_gcjpleq)
    REGISTRY["GCJPLAC_ababac"] = GCRateFunction("GCJPLAC_ababac", ["a1", "b1", "a2", "b2", "a3", "c3", "fv"], "custom-rate", extract_params=_extract_gcjplac)
    # gc-rational-M (3)
    REGISTRY["GC_EPO_a"] = GCRateFunction("GC_EPO_a", ["a1", "e1", "m1"], "custom-rate", extract_params=_extract_gc_epo)
    REGISTRY["GC_GLYXNO3_ac"] = GCRateFunction("GC_GLYXNO3_ac", ["a0", "c0"], "custom-rate", extract_params=_extract_gc_glyxno3)
    REGISTRY["GC_DMSOH_acac"] = GCRateFunction("GC_DMSOH_acac", ["a0", "c0", "a1", "c1"], "custom-rate", extract_params=_extract_gc_dmsoh)
    # gc-arr-mobius (7)
    REGISTRY["GC_ISO1"] = GCRateFunction("GC_ISO1", ["a0", "b0", "c0", "d0", "e0", "f0", "g0"], "custom-rate", extract_params=_extract_gc_iso1)
    REGISTRY["GC_ISO2"] = GCRateFunction("GC_ISO2", ["a0", "b0", "c0", "d0", "e0", "f0", "g0"], "custom-rate", extract_params=_extract_gc_iso2)
    REGISTRY["GC_TBRANCH_1_acac"] = GCRateFunction("GC_TBRANCH_1_acac", ["a0", "c0", "a1", "c1"], "custom-rate", extract_params=_extract_gc_tbranch)
    REGISTRY["GC_GLYCOH_A_a"] = GCRateFunction("GC_GLYCOH_A_a", ["a0"], "custom-rate", extract_params=_extract_gc_glycoh_a)
    REGISTRY["GC_GLYCOH_B_a"] = GCRateFunction("GC_GLYCOH_B_a", ["a0"], "custom-rate", extract_params=_extract_gc_glycoh_b)
    REGISTRY["GC_HACOH_A_ac"] = GCRateFunction("GC_HACOH_A_ac", ["a0", "c0"], "custom-rate", extract_params=_extract_gc_hacoh_a)
    REGISTRY["GC_HACOH_B_ac"] = GCRateFunction("GC_HACOH_B_ac", ["a0", "c0"], "custom-rate", extract_params=_extract_gc_hacoh_b)
    # Frozen schemas (2)
    REGISTRY["GC_HO2HO2_acac"] = GCRateFunction("GC_HO2HO2_acac", ["a0", "c0", "a1", "c1"], "custom-rate", extract_params=_extract_gc_ho2ho2)
    REGISTRY["TUNPLUS_abcde"] = GCRateFunction("TUNPLUS_abcde", ["a0", "b0", "c0", "d0", "e0"], "custom-rate", extract_params=_extract_tunplus)
    # carbon mechanism host slots (2) — HEMCO-supplied array elements used
    # directly as KPP rate expressions; outside the 6-class taxonomy
    REGISTRY["K_TROP"] = GCRateFunction("K_TROP", ["index"], "custom-rate", extract_params=_extract_k_trop)
    REGISTRY["K_STRAT"] = GCRateFunction("K_STRAT", ["index"], "custom-rate", extract_params=_extract_k_strat)


_register_geoschem_functions()
