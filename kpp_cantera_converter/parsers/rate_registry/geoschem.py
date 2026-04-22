"""GEOS-Chem specific rate function entries for the rate registry."""

from .base import GCRateFunction, REGISTRY, _custom_rate

# ---------------------------------------------------------------------------
# GEOS-Chem constants
# ---------------------------------------------------------------------------

_FYRNO3_C1 = 3.0e-4
_ONE_MINUS_FYRNO3_C1 = 1.0 - _FYRNO3_C1

# ---------------------------------------------------------------------------
# RO2+NO promoted extractors (Arrhenius with constant yield factors)
# ---------------------------------------------------------------------------

def _extract_ro2no_a1_ac(args: list[float]) -> dict:
    a0, c0 = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a0 * _FYRNO3_C1, "b": 0.0, "Ea": -c0}

def _extract_ro2no_b1_ac(args: list[float]) -> dict:
    a0, c0 = args[0], args[1]
    return {"cantera_type": "arrhenius", "A": a0 * _ONE_MINUS_FYRNO3_C1, "b": 0.0, "Ea": -c0}

# ---------------------------------------------------------------------------
# Multi-channel extractors (return list[dict])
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
# Custom-rate extractors (one-liners using _custom_rate from base)
# ---------------------------------------------------------------------------

def _extract_gc_ho2ho2(args):    return _custom_rate("gc-ho2ho2", ["a0","c0","a1","c1"], args)
def _extract_gc_tbranch(args):    return _custom_rate("gc-temperature-branch", ["a0","c0","a1","c1"], args)
def _extract_gc_ro2ho2(args):     return _custom_rate("gc-ro2ho2", ["a0","c0","a1"], args)
def _extract_gc_ro2no_a2(args):   return _custom_rate("gc-ro2-no-additional-carbon", ["a0","c0","a1"], args, {"branch": "A"})
def _extract_gc_ro2no_b2(args):   return _custom_rate("gc-ro2-no-additional-carbon", ["a0","c0","a1"], args, {"branch": "B"})
def _extract_gc_iso1(args):       return _custom_rate("gc-iso", ["a0","b0","c0","d0","e0","f0","g0"], args, {"branch": "1"})
def _extract_gc_iso2(args):       return _custom_rate("gc-iso", ["a0","b0","c0","d0","e0","f0","g0"], args, {"branch": "2"})
def _extract_gc_epo(args):        return _custom_rate("gc-epo", ["a1","e1","m1"], args)
def _extract_gc_nit(args):        return _custom_rate("gc-nit-alk", ["a0","b0","c0","n","x0","y0"], args, {"branch": "nit"})
def _extract_gc_alk(args):        return _custom_rate("gc-nit-alk", ["a0","b0","c0","n","x0","y0"], args, {"branch": "alk"})
def _extract_tunplus(args):       return _custom_rate("gc-tunneling-plus", ["a0","b0","c0","d0","e0"], args)
def _extract_gc_dmsoh(args):      return _custom_rate("gc-dmsoh", ["a0","c0","a1","c1"], args)
def _extract_gc_glyxno3(args):    return _custom_rate("gc-glyxno3", ["a0","c0"], args)
def _extract_gc_glycoh_a(args):   return _custom_rate("gc-glycoh", ["a0"], args, {"branch": "A"})
def _extract_gc_glycoh_b(args):   return _custom_rate("gc-glycoh", ["a0"], args, {"branch": "B"})
def _extract_gc_hacoh_a(args):    return _custom_rate("gc-hacoh", ["a0","c0"], args, {"branch": "A"})
def _extract_gc_hacoh_b(args):    return _custom_rate("gc-hacoh", ["a0","c0"], args, {"branch": "B"})

# ---------------------------------------------------------------------------
# Registration
# ---------------------------------------------------------------------------

def _register_geoschem_functions():
    REGISTRY["GC_RO2NO_A1_ac"] = GCRateFunction("GC_RO2NO_A1_ac", ["a0","c0"], "arrhenius", extract_params=_extract_ro2no_a1_ac)
    REGISTRY["GC_RO2NO_B1_ac"] = GCRateFunction("GC_RO2NO_B1_ac", ["a0","c0"], "arrhenius", extract_params=_extract_ro2no_b1_ac)
    REGISTRY["ARRPLUS_ade"] = GCRateFunction("ARRPLUS_ade", ["a0","d0","e0"], "arrhenius", extract_params=_extract_arrplus_ade)
    REGISTRY["ARRPLUS_abde"] = GCRateFunction("ARRPLUS_abde", ["a0","b0","d0","e0"], "arrhenius", extract_params=_extract_arrplus_abde)
    REGISTRY["GC_HO2HO2_acac"] = GCRateFunction("GC_HO2HO2_acac", ["a0","c0","a1","c1"], "custom-rate", extract_params=_extract_gc_ho2ho2)
    REGISTRY["GC_TBRANCH_1_acac"] = GCRateFunction("GC_TBRANCH_1_acac", ["a0","c0","a1","c1"], "custom-rate", extract_params=_extract_gc_tbranch)
    REGISTRY["GC_RO2HO2_aca"] = GCRateFunction("GC_RO2HO2_aca", ["a0","c0","a1"], "custom-rate", extract_params=_extract_gc_ro2ho2)
    REGISTRY["GC_RO2NO_A2_aca"] = GCRateFunction("GC_RO2NO_A2_aca", ["a0","c0","a1"], "custom-rate", extract_params=_extract_gc_ro2no_a2)
    REGISTRY["GC_RO2NO_B2_aca"] = GCRateFunction("GC_RO2NO_B2_aca", ["a0","c0","a1"], "custom-rate", extract_params=_extract_gc_ro2no_b2)
    REGISTRY["GC_ISO1"] = GCRateFunction("GC_ISO1", ["a0","b0","c0","d0","e0","f0","g0"], "custom-rate", extract_params=_extract_gc_iso1)
    REGISTRY["GC_ISO2"] = GCRateFunction("GC_ISO2", ["a0","b0","c0","d0","e0","f0","g0"], "custom-rate", extract_params=_extract_gc_iso2)
    REGISTRY["GC_EPO_a"] = GCRateFunction("GC_EPO_a", ["a1","e1","m1"], "custom-rate", extract_params=_extract_gc_epo)
    REGISTRY["GC_NIT"] = GCRateFunction("GC_NIT", ["a0","b0","c0","n","x0","y0"], "custom-rate", extract_params=_extract_gc_nit)
    REGISTRY["GC_ALK"] = GCRateFunction("GC_ALK", ["a0","b0","c0","n","x0","y0"], "custom-rate", extract_params=_extract_gc_alk)
    REGISTRY["TUNPLUS_abcde"] = GCRateFunction("TUNPLUS_abcde", ["a0","b0","c0","d0","e0"], "custom-rate", extract_params=_extract_tunplus)
    REGISTRY["GC_DMSOH_acac"] = GCRateFunction("GC_DMSOH_acac", ["a0","c0","a1","c1"], "custom-rate", extract_params=_extract_gc_dmsoh)
    REGISTRY["GC_GLYXNO3_ac"] = GCRateFunction("GC_GLYXNO3_ac", ["a0","c0"], "custom-rate", extract_params=_extract_gc_glyxno3)
    REGISTRY["GC_GLYCOH_A_a"] = GCRateFunction("GC_GLYCOH_A_a", ["a0"], "custom-rate", extract_params=_extract_gc_glycoh_a)
    REGISTRY["GC_GLYCOH_B_a"] = GCRateFunction("GC_GLYCOH_B_a", ["a0"], "custom-rate", extract_params=_extract_gc_glycoh_b)
    REGISTRY["GC_HACOH_A_ac"] = GCRateFunction("GC_HACOH_A_ac", ["a0","c0"], "custom-rate", extract_params=_extract_gc_hacoh_a)
    REGISTRY["GC_HACOH_B_ac"] = GCRateFunction("GC_HACOH_B_ac", ["a0","c0"], "custom-rate", extract_params=_extract_gc_hacoh_b)

_register_geoschem_functions()
