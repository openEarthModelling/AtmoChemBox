"""Tests for the hand-authored gc-het-uptake lookup table (het_uptake.py).

Two INDEPENDENT implementations must agree at sampled environmental states:

  1. the schema evaluator — evaluates the emitted het-params against a
     synthetic state dict.  This is the contract the Julia runtime
     (GEOS_Chem_Het.jl) will implement; keeping it in the test file makes
     the contract executable.
  2. the Fortran reference — direct transcription of the KPP function
     bodies in origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90
     (rateLawUtilFuncs.F90 for Ars_L1k/kIIR1Ltd/CloudHet).

Functions whose gamma comes from a kernel (gam-no3, gam-o3-br, epox) or the
N2O5_InorgOrg coating channel are exercised in the Julia kernel test
(julia_runner/test/test_geos_het_rates.jl); here they are covered for table shape only.
"""

import math

import pytest

from kpp_cantera_converter.parsers.rate_registry import lookup_function
from kpp_cantera_converter.parsers.rate_registry.heterogeneous import (
    _HET_UPTAKE_FUNCTIONS,
)
from kpp_cantera_converter.parsers.rate_registry.het_uptake import (
    HET_MW,
    UPTAKE_TABLE,
)

MW = HET_MW
DUST = ["DU1", "DU2", "DU3", "DU4", "DU5", "DU6", "DU7"]
ALL_SURFACES = DUST + ["SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC"]


# ══════════════════════════════════════════════════════════════════════
# Fortran reference kernels (rateLawUtilFuncs.F90) — transcribed verbatim
# ══════════════════════════════════════════════════════════════════════

def _safe_div(a, b, default):
    return default if b == 0.0 else a / b


def ars_l1k_f(area, radius, gamma, srMw, st):
    """Ars_L1k (rateLawUtilFuncs.F90:77)."""
    if gamma < 1.0e-30 or radius < 1.0e-30:
        return 0.0
    dfkg = (9.45e17 / st["NUMDEN"]) * math.sqrt(st["T"]) * \
        math.sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    return area / ((radius / dfkg)
                   + 2.749064e-4 * srMw / (gamma * math.sqrt(st["T"])))


def kiir1_ltd_f(conc_gas, conc_educt, k_source):
    """kIIR1Ltd (rateLawUtilFuncs.F90:98) — HET_MIN_LIFE = 1e-3 s."""
    if conc_educt < 1.0:
        return 0.0
    k_i_gas = k_source
    k_i_educt = k_i_gas * conc_gas / conc_educt
    k_ii = k_i_gas / conc_educt
    if k_i_gas > 0.0:
        life_a = 1.0 / k_i_gas
        life_b = 1.0 / k_i_educt
        if life_a < life_b and life_a < 1.0e-3:
            k_ii = 1.0e3 / conc_educt
        elif life_b < 1.0e-3:
            k_ii = 1.0e3 / conc_gas
    return k_ii


def cloud_het_f(st, sr_mw, gam_liq, gam_ice, br_liq, br_ice):
    """CloudHet (rateLawUtilFuncs.F90:142) — tauc = 3600 s."""
    if st["CldFr"] < 1.0e-4 or st["aLiq"] + st["aIce"] <= 0.0:
        return 0.0
    k_i = k_ib = 0.0
    if br_liq > 0.0:
        area = _safe_div(st["aLiq"], st["CldFr"], 0.0)
        if area > 0.0:
            k_tmp = ars_l1k_f(area, st["rLiq"], gam_liq, sr_mw, st)
            k_i += k_tmp
            k_ib += k_tmp * br_liq
    if br_ice > 0.0:
        area = _safe_div(st["aIce"], st["CldFr"], 0.0)
        if area > 0.0:
            k_tmp = ars_l1k_f(area, st["rIce"], gam_ice, sr_mw, st)
            k_i += k_tmp
            k_ib += k_tmp * br_ice
    branch = _safe_div(k_ib, k_i, 0.0)
    if not branch > 0.0:
        return 0.0
    kk = k_i * 3600.0
    ff = min(_safe_div(st["CldFr"], st["ClearFr"], 1.0e30), 1.0e30)
    xx = (ff - kk - 1.0) / 2.0 + math.sqrt(
        1.0 + ff * ff + kk * kk + 2.0 * ff + 2.0 * kk - 2.0 * ff * kk) / 2.0
    xx = max(xx, 0.0)
    k_het = k_i / (1.0 + _safe_div(1.0, xx, 1.0e30))
    return k_het * branch


# ══════════════════════════════════════════════════════════════════════
# Fortran reference function bodies (fullchem_RateLawFuncs.F90)
# ══════════════════════════════════════════════════════════════════════

def ref_ho2uptk(st):                                    # :1461
    sr = math.sqrt(MW["HO2"])
    return sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s],
                         st["gamma_HO2"], sr, st)
               for s in DUST + ["SUL", "BKC", "ORC", "SSA", "SSC"])


def _so2_uptk(st, gamma_field):                          # 14.8.0 :1195-:1315
    """The shared SO2uptkby* prologue: the SUL+ORC resistor pair behind the
    rh>=50 gate (RH_50_PERCENT = 50), srMw = SR_MW(ind_SO2)."""
    if st["RELHUM"] < 50.0:
        return 0.0
    sr = math.sqrt(MW["SO2"])
    g = st[gamma_field]
    return (ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], g, sr, st)
            + ars_l1k_f(st["xArea"]["ORC"], st["xRadi"]["ORC"], g, sr, st))


def ref_so2uptk_tmio2(st):                              # 14.8.0 :1195
    return _so2_uptk(st, "gamma_SO2_TMI")


def ref_so2uptk_h2o2(st):                               # 14.8.0 :1218
    k = _so2_uptk(st, "gamma_SO2_H2O2")
    return k if st["RELHUM"] < 50.0 else \
        kiir1_ltd_f(st["C"]["H2O2"], st["C"]["SO2"], k)


def ref_so2uptk_no2(st):                                # 14.8.0 :1242
    k = _so2_uptk(st, "gamma_SO2_NO2")
    return k if st["RELHUM"] < 50.0 else \
        kiir1_ltd_f(st["C"]["NO2"], st["C"]["SO2"], k)


def ref_so2uptk_o3(st):                                 # 14.8.0 :1267
    k = _so2_uptk(st, "gamma_SO2_O3")
    return k if st["RELHUM"] < 50.0 else \
        kiir1_ltd_f(st["C"]["O3"], st["C"]["SO2"], k)


def ref_so2uptk_ch2o(st):                               # 14.8.0 :1292
    k = _so2_uptk(st, "gamma_SO2_CH2O")
    return k if st["RELHUM"] < 50.0 else \
        kiir1_ltd_f(st["C"]["CH2O"], st["C"]["SO2"], k)


def ref_no2uptk(st):                                    # :2928
    sr = math.sqrt(MW["NO2"])
    k = sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], 1.0e-8, sr, st)
            for s in DUST)
    k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 5.0e-6, sr, st)
    k += ars_l1k_f(st["xArea"]["BKC"], st["xRadi"]["BKC"], 1.0e-4, sr, st)
    k += ars_l1k_f(st["xArea"]["ORC"], st["xRadi"]["ORC"], 1.0e-6, sr, st)
    rh = st["RELHUM"]
    if rh < 40.0:
        g = 1.0e-8
    elif rh > 70.0:
        g = 1.0e-4
    else:
        g = 1.0e-8 + (1.0e-4 - 1.0e-8) * (rh - 40.0) / 30.0
    k += ars_l1k_f(st["xArea"]["SSA"], st["xRadi"]["SSA"], g, sr, st)
    k += ars_l1k_f(st["xArea"]["SSC"], st["xRadi"]["SSC"], g, sr, st)
    k += ars_l1k_f(st["xArea"]["SLA"], st["xRadi"]["SLA"], 1.0e-4, sr, st)
    k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 1.0e-4, sr, st)
    k += cloud_het_f(st, sr, 1.0e-8, 0.0, 1.0, 0.0)
    return k


def ref_no3uptk(st):                                    # :3017
    sr = math.sqrt(MW["NO3"])
    k = sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], 0.01, sr, st)
            for s in DUST)
    g = 2.0e-4 if st["RELHUM"] < 50.0 else 1.0e-3
    k += ars_l1k_f(st["xArea"]["BKC"], st["xRadi"]["BKC"], g, sr, st)
    k += ars_l1k_f(st["xArea"]["ORC"], st["xRadi"]["ORC"], 5.0e-3, sr, st)
    k += ars_l1k_f(st["xArea"]["SLA"], st["xRadi"]["SLA"], 0.1, sr, st)
    k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.1, sr, st)
    k += cloud_het_f(st, sr, 2.0e-3, 1.0e-3, 1.0, 1.0)
    return k


def ref_n2o5_strat_hcl(st):                             # :2899
    sr = math.sqrt(MW["N2O5"])
    k = 0.0
    if st["stratBox"]:
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][2]
        g = 0.003 if st["natSurface"] else 0.03
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], g, sr, st)
    return kiir1_ltd_f(st["C"]["N2O5"], st["C"]["HCl"], k)


def ref_n2o5_cloud(st):                                 # :2881
    sr = math.sqrt(MW["N2O5"])
    const = 0.03 / 0.019
    gam = const * math.exp(-25.5265 + 9283.76 / st["T"]
                           - 851801.0 / st["T"] ** 2)
    return cloud_het_f(st, sr, gam, 0.02, 1.0, 1.0)


def ref_oh_uptk_salacl(st):                             # :3244
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW["OH"])
    g = 0.04 * st["Cl_conc_SSA"]
    k = ars_l1k_f(st["aClArea"], st["aClRadi"], g, sr, st)
    return kiir1_ltd_f(st["C"]["OH"], st["C"]["SALACL"], k)


def ref_oh_uptk_salccl(st):                             # :3263
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW["OH"])
    g = 0.04 * st["Cl_conc_SSC"]
    k = ars_l1k_f(st["xArea"]["SSC"], st["xRadi"]["SSC"], g, sr, st)
    return kiir1_ltd_f(st["C"]["OH"], st["C"]["SALCCL"], k)


def ref_hbr_uptk_sala(st):                              # :1423
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW["HBr"])
    g = 1.3e-8 * math.exp(4290.0 / st["T"])
    return ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st)


def ref_hbr_uptk_salc(st):                              # :1440
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW["HBr"])
    g = 1.3e-8 * math.exp(4290.0 / st["T"])
    return ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"],
                     st["xRadi"]["SSC"], g, sr, st)


def ref_i_uptk_sulf(species, gam, st):                  # :2371
    sr = math.sqrt(MW[species])
    k = ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], gam, sr, st)
    k += ars_l1k_f(st["xArea"]["SLA"], st["xRadi"]["SLA"], gam, sr, st)
    return k


def ref_i_uptk_sala(species, gam, st):                  # :2388
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW[species])
    return ars_l1k_f(st["xArea"]["SSA"], st["xRadi"]["SSA"], gam, sr, st)


def ref_i_uptk_salc(species, gam, st):                  # :2424
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW[species])
    return ars_l1k_f(st["xArea"]["SSC"], st["xRadi"]["SSC"], gam, sr, st)


def ref_i_uptk_alksala(species, gam, st):               # :2404
    if st["stratBox"]:
        return 0.0
    if st["SSA_is_Alk"]:
        sr = math.sqrt(MW[species])
        return ars_l1k_f(st["f_Alk_SSA"] * st["xArea"]["SSA"],
                         st["xRadi"]["SSA"], gam, sr, st)
    return 0.0


def ref_i_uptk_alksalc(species, gam, st):               # :2440
    if st["stratBox"]:
        return 0.0
    if st["SSC_is_Alk"]:
        sr = math.sqrt(MW[species])
        return ars_l1k_f(st["f_Alk_SSC"] * st["xArea"]["SSC"],
                         st["xRadi"]["SSC"], gam, sr, st)
    return 0.0


def ref_iono2_uptk(st):                                 # :2544
    sr = math.sqrt(MW["IONO2"])
    g = max(0.0021 * st["T"] - 0.561, 0.0)
    k = ars_l1k_f(st["ClearFr"] * st["xArea"]["SUL"],
                 st["xRadi"]["SUL"], g, sr, st)
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][6]
    g2 = 0.001 if st["natSurface"] else 0.3
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["IIC"],
                   st["xRadi"]["IIC"], g2, sr, st)
    k += cloud_het_f(st, sr, 0.01, 0.01, 1.0, 1.0)
    return kiir1_ltd_f(st["C"]["IONO2"], st["C"]["H2O"], k)


def ref_glyx_uptk(species, st):                         # :3286
    if st["RELHUM"] < 35.0:
        return 0.0
    sr = math.sqrt(MW[species])
    g = 4.4e-3 if st["SUNCOS"] > 0.0 else 8.0e-6
    return ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], g, sr, st)


def ref_mgly_uptk(species, st):                         # :3412
    if st["RELHUM"] < 35.0:
        return 0.0
    sr = math.sqrt(MW[species])
    return ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 3.6e-7, sr, st)


def ref_voc_uptk(species, gam, st):                     # :3436
    if st["RELHUM"] < 35.0:
        return 0.0
    sr = math.sqrt(MW[species])
    return sum(ars_l1k_f(st["xArea"][s], st["xRadi"][s], gam, sr, st)
               for s in ["SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC"])


# ══════════════════════════════════════════════════════════════════════
# Schema evaluator — the executable Julia-port contract
# ══════════════════════════════════════════════════════════════════════

def eval_gamma(g, st):
    if "const" in g:
        return g["const"]
    if "ref" in g:
        return st[g["ref"]]
    if "T" in g:
        a, b = g["T"]
        return a * math.exp(b / st["T"])
    if "T2" in g:
        a, b0, b1, b2 = g["T2"]
        return a * math.exp(b0 + b1 / st["T"] + b2 / st["T"] ** 2)
    if "Tlin" in g:
        a, b = g["Tlin"]
        return max(a * st["T"] + b, 0.0)
    if "day-night" in g:
        return g["day-night"][0] if st["SUNCOS"] > 0.0 else g["day-night"][1]
    if "rh" in g:
        (r0, v0), (r1, v1) = g["rh"]
        rh = st["RELHUM"]
        if rh <= r0:
            return v0
        if rh >= r1:
            return v1
        return v0 + (v1 - v0) * (rh - r0) / (r1 - r0)
    if "rh-step" in g:
        split, lo, hi = g["rh-step"]
        return lo if st["RELHUM"] < split else hi
    if "ice-nat" in g:
        return g["ice-nat"][1] if st["natSurface"] else g["ice-nat"][0]
    if "lin" in g:
        a, field = g["lin"]
        return a * st[field]
    raise NotImplementedError(f"gamma kernel form not testable here: {g}")


def _surface(st, name):
    if name == "ACL":
        return st["aClArea"], st["aClRadi"]
    return st["xArea"][name], st["xRadi"][name]


def eval_term(term, sr_mw, st):
    if "cloud" in term:
        c = term["cloud"]
        br_liq = st[c["brLiq"]] if isinstance(c["brLiq"], str) else c["brLiq"]
        br_ice = st[c["brIce"]] if isinstance(c["brIce"], str) else c["brIce"]
        return cloud_het_f(st, sr_mw,
                           eval_gamma(c["gamLiq"], st),
                           eval_gamma(c["gamIce"], st), br_liq, br_ice)
    if "n2o5-inorgorg" in term:
        raise NotImplementedError("n2o5-inorgorg kernel (Julia tests)")

    area_scale = 1.0
    if term.get("clear"):
        area_scale *= st["ClearFr"]
    if "scale" in term:
        area_scale *= st[term["scale"]]
    if "gate" in term and not st[term["gate"]]:
        return 0.0
    if "kheti" in term:
        return sum(st["xArea"][s] * st["KHETI_SLA"][term["kheti"]]
                   for s in term["surfaces"])
    gam = eval_gamma(term["gamma"], st)
    k = 0.0
    for s in term["surfaces"]:
        area, radi = _surface(st, s)
        k += ars_l1k_f(area * area_scale, radi, gam, sr_mw, st)
    return k


def eval_uptake(params, st):
    for gate in params.get("gates", []):
        if gate == "troposphere" and st["stratBox"]:
            return 0.0
        if gate == "stratosphere" and not st["stratBox"]:
            return 0.0
        if gate == "rh>=35" and st["RELHUM"] < 35.0:
            return 0.0
        if gate == "rh>=50" and st["RELHUM"] < 50.0:
            return 0.0
    sr_mw = math.sqrt(params["mw"])
    k = sum(eval_term(t, sr_mw, st) for t in params["terms"])
    if "second-order" in params:
        gas = params["mw-species"]
        k = kiir1_ltd_f(st["C"][gas], st["C"][params["second-order"]], k)
    if "state-second-order" in params:
        # kii-limiting names kIIR1Ltd's LIMITING first argument: the 14.8.0
        # SO2uptkby* rows pass the co-reactant (SO2 is the abundant educt),
        # the halide rows pass the mw-species
        gas, educt = params["mw-species"], params["state-second-order"]
        if params.get("kii-limiting") == "educt":
            k = kiir1_ltd_f(st["C"][educt], st["C"][gas], k)
        else:
            k = kiir1_ltd_f(st["C"][gas], st["C"][educt], k)
    return k


# ══════════════════════════════════════════════════════════════════════
# Sampled environmental states
# ══════════════════════════════════════════════════════════════════════

def _base_state():
    areas = {  # cm2/cm3 — distinct nonzero values for every bin
        "DU1": 3.1e-10, "DU2": 2.2e-10, "DU3": 1.3e-9, "DU4": 4.4e-10,
        "DU5": 5.5e-10, "DU6": 6.6e-10, "DU7": 7.7e-10,
        "SUL": 1.6e-7, "BKC": 8.8e-10, "ORC": 9.9e-8,
        "SSA": 2.1e-7, "SSC": 4.3e-7, "SLA": 5.4e-8, "IIC": 6.5e-9,
    }
    radii = {s: 0.8e-5 + 0.3e-5 * i for i, s in enumerate(ALL_SURFACES)}
    return {
        "T": 288.0, "NUMDEN": 2.5e19, "SUNCOS": 0.5, "RELHUM": 55.0,
        "stratBox": False, "natSurface": False,
        "CldFr": 0.2, "ClearFr": 0.8,
        "xArea": areas, "xRadi": radii,
        "aClArea": 3.0e-8, "aClRadi": 1.2e-5,
        "aLiq": 1.0e-6, "aIce": 1.0e-7, "rLiq": 1.0e-3, "rIce": 5.0e-3,
        "gamma_HO2": 0.2,
        "gamma_SO2_TMI": 0.05, "gamma_SO2_H2O2": 0.11,
        "gamma_SO2_O3": 0.09, "gamma_SO2_NO2": 0.02,
        "gamma_SO2_CH2O": 0.03,
        "KHETI_SLA": {1: 1.0e-4, 2: 5.0e-5, 6: 3.0e-5},
        "Cl_conc_SSA": 5.5, "Cl_conc_SSC": 5.5,
        "f_Acid_SSA": 0.3, "f_Acid_SSC": 0.4,
        "f_Alk_SSA": 0.25, "f_Alk_SSC": 0.35,
        "SSA_is_Acid": True, "SSC_is_Acid": False,
        "SSA_is_Alk": True, "SSC_is_Alk": False,
        "C": {
            "H2O": 5.0e16, "HCl": 2.0e9, "SALACL": 4.0e8, "SALCCL": 3.0e8,
            "BrSALA": 1.0e6, "BrSALC": 2.0e6, "OH": 1.0e6, "N2O5": 1.0e9,
            "IONO2": 1.0e7,
            # the SO2uptkby* kIIR1Ltd fold reads both reactants
            "SO2": 4.0e10, "H2O2": 2.0e9, "O3": 7.0e11, "NO2": 5.0e10,
            "CH2O": 1.0e10,
        },
    }


STATES = {
    "trop_day": _base_state(),
    "trop_night_dry": {**_base_state(), "SUNCOS": -0.1, "RELHUM": 30.0,
                       "T": 273.15, "NUMDEN": 2.7e19},
    "trop_humid": {**_base_state(), "RELHUM": 80.0, "CldFr": 0.05,
                   "ClearFr": 0.95},
    "strat_nat": {**_base_state(), "stratBox": True, "natSurface": True,
                  "T": 215.0, "NUMDEN": 5.0e18, "RELHUM": 10.0,
                  "SUNCOS": 0.3},
}


# ══════════════════════════════════════════════════════════════════════
# Tests
# ══════════════════════════════════════════════════════════════════════

class TestTableCompleteness:
    def test_table_covers_all_32_uptake_functions(self):
        assert set(UPTAKE_TABLE) == set(_HET_UPTAKE_FUNCTIONS)

    def test_fixed_mw_species_exist(self):
        for name, spec in UPTAKE_TABLE.items():
            if spec["mw"] != "@srMw":
                assert spec["mw"] in HET_MW, f"{name}: {spec['mw']} not in HET_MW"

    def test_eqn_sr_mw_species_covered(self):
        """Every SR_MW(ind_X) call site in fullchem.eqn is in HET_MW."""
        import re
        eqn = open("origin_mechanisms/geoschem_14.5.0/fullchem.eqn").read()
        species = set(re.findall(r"SR_MW\(ind_([A-Za-z0-9_]+)\)", eqn))
        missing = species - set(HET_MW)
        assert not missing, f"species missing from HET_MW: {sorted(missing)}"

    def test_terms_use_known_keys(self):
        allowed_term = {"surfaces", "gamma", "clear", "scale", "gate",
                        "kheti", "cloud", "n2o5-inorgorg"}
        allowed_gamma = {"const", "T", "T2", "Tlin", "day-night", "rh",
                         "rh-step", "ice-nat", "ref", "lin", "@raw", "from",
                         "do-scale", "scale", "water", "conc", "radius"}
        for name, spec in UPTAKE_TABLE.items():
            for term in spec["terms"]:
                unknown = set(term) - allowed_term
                assert not unknown, f"{name}: unknown term keys {unknown}"
                if "gamma" in term:
                    unknown = set(term["gamma"]) - allowed_gamma
                    assert not unknown, f"{name}: unknown gamma keys {unknown}"
                if "cloud" in term:
                    assert set(term["cloud"]) == {"gamLiq", "gamIce",
                                                  "brLiq", "brIce"}, name
                    assert "gamIce" in term["cloud"] and "gamLiq" in term["cloud"]


class TestExtraction:
    """Extractor merges call-site literals into the table schema."""

    def test_fixed_mw_function(self):
        r = lookup_function("HO2uptk1stOrd", [])
        assert r["mw"] == pytest.approx(33.01)
        assert r["mw-species"] == "HO2"
        assert r["terms"][0]["gamma"] == {"ref": "gamma_HO2"}
        assert "second-order" not in r and "gates" not in r

    def test_second_order_and_gates(self):
        r = lookup_function("N2O5uptkBySALACl", [])
        assert r["second-order"] == "SALACL"
        assert r["gates"] == ["troposphere"]

    def test_so2_uptk_schema_keys(self):
        """The 14.8.0 SO2uptkby* rows: rh>=50 gate, gamma refs, and the
        state-second-order + kii-limiting pair on the 4 limited variants."""
        r = lookup_function("SO2uptkbyTMIO2", [], raw_args=("State_Het",))
        assert r["mw-species"] == "SO2"
        assert r["mw"] == pytest.approx(64.04)
        assert r["gates"] == ["rh>=50"]
        assert r["terms"][0]["surfaces"] == ["SUL", "ORC"]
        assert r["terms"][0]["gamma"] == {"ref": "gamma_SO2_TMI"}
        assert "state-second-order" not in r
        assert "kii-limiting" not in r
        for fname, educt, gref in (
                ("SO2uptkbyH2O2", "H2O2", "gamma_SO2_H2O2"),
                ("SO2uptkbyO3", "O3", "gamma_SO2_O3"),
                ("SO2uptkbyNO2", "NO2", "gamma_SO2_NO2"),
                ("SO2uptkbyCH2O", "CH2O", "gamma_SO2_CH2O")):
            r = lookup_function(fname, [], raw_args=("State_Het",))
            assert r["state-second-order"] == educt, fname
            assert r["kii-limiting"] == "educt", fname
            assert r["terms"][0]["gamma"] == {"ref": gref}, fname
            assert "second-order" not in r, fname

    def test_voc_gamma_from_raw_literal(self):
        r = lookup_function(
            "VOCuptk1stOrd", [],
            raw_args=("SR_MW(ind_IHN2)", "5.0E-2_dp", "State_Het"))
        assert r["mw-species"] == "IHN2"
        assert r["mw"] == pytest.approx(147.15)
        assert r["terms"][0]["gamma"] == {"const": 0.05}

    def test_iepox_do_scale_true_only_for_hmml(self):
        r_t = lookup_function(
            "IEPOXuptk1stOrd", [],
            raw_args=("SR_MW(ind_HMML)", ".TRUE.", "State_Het"))
        r_f = lookup_function(
            "IEPOXuptk1stOrd", [],
            raw_args=("SR_MW(ind_IEPOXA)", ".FALSE.", "State_Het"))
        assert r_t["terms"][0]["gamma"]["do-scale"] is True
        assert r_f["terms"][0]["gamma"]["do-scale"] is False

    def test_missing_raw_args_raise(self):
        with pytest.raises(ValueError, match="SR_MW"):
            lookup_function("VOCuptk1stOrd", [])

    def test_extractor_does_not_mutate_table(self):
        before = repr(UPTAKE_TABLE["VOCuptk1stOrd"])
        lookup_function("VOCuptk1stOrd", [],
                        raw_args=("SR_MW(ind_LVOC)", "1.0_dp", "State_Het"))
        assert repr(UPTAKE_TABLE["VOCuptk1stOrd"]) == before


# (function, lookup args, reference) — recomputation at every sampled state
RECOMPUTE_CASES = [
    ("HO2uptk1stOrd", (), lambda st: ref_ho2uptk(st)),
    ("NO2uptk1stOrdAndCloud", (), lambda st: ref_no2uptk(st)),
    ("NO3uptk1stOrdAndCloud", (), lambda st: ref_no3uptk(st)),
    ("N2O5uptkByStratHCl", (), lambda st: ref_n2o5_strat_hcl(st)),
    ("N2O5uptkByCloud", (), lambda st: ref_n2o5_cloud(st)),
    ("OHuptkBySALACl", (), lambda st: ref_oh_uptk_salacl(st)),
    ("OHuptkBySALCCl", (), lambda st: ref_oh_uptk_salccl(st)),
    ("HBrUptkBySALA", (), lambda st: ref_hbr_uptk_sala(st)),
    ("HBrUptkBySALC", (), lambda st: ref_hbr_uptk_salc(st)),
    ("IONO2uptkByH2O", (), lambda st: ref_iono2_uptk(st)),
    ("GLYXuptk1stOrd", ("SR_MW(ind_GLYX)", "State_Het"),
     lambda st: ref_glyx_uptk("GLYX", st)),
    ("MGLYuptk1stOrd", ("SR_MW(ind_PYAC)", "State_Het"),
     lambda st: ref_mgly_uptk("PYAC", st)),
    ("VOCuptk1stOrd", ("SR_MW(ind_LVOC)", "1.0_dp", "State_Het"),
     lambda st: ref_voc_uptk("LVOC", 1.0, st)),
    ("VOCuptk1stOrd", ("SR_MW(ind_IHN2)", "5.0E-2_dp", "State_Het"),
     lambda st: ref_voc_uptk("IHN2", 5.0e-2, st)),
    ("VOCuptk1stOrd", ("SR_MW(ind_NPHEN)", "1.0E-2_dp", "State_Het"),
     lambda st: ref_voc_uptk("NPHEN", 1.0e-2, st)),
    ("IuptkBySulf1stOrd", ("SR_MW(ind_HI)", "0.10_dp", "State_Het"),
     lambda st: ref_i_uptk_sulf("HI", 0.10, st)),
    ("IuptkBySALA1stOrd", ("SR_MW(ind_I2O3)", "0.02_dp", "State_Het"),
     lambda st: ref_i_uptk_sala("I2O3", 0.02, st)),
    ("IuptkBySALC1stOrd", ("SR_MW(ind_I2O4)", "0.02_dp", "State_Het"),
     lambda st: ref_i_uptk_salc("I2O4", 0.02, st)),
    ("IuptkByAlkSALA1stOrd", ("SR_MW(ind_HOI)", "0.01_dp", "State_Het"),
     lambda st: ref_i_uptk_alksala("HOI", 0.01, st)),
    ("IuptkByAlkSALC1stOrd", ("SR_MW(ind_IONO2)", "0.01_dp", "State_Het"),
     lambda st: ref_i_uptk_alksalc("IONO2", 0.01, st)),
    # 14.8.0 SO2uptkby* (Travis2025) — the rh>=50 gate exercises both edges
    # across STATES (trop_night_dry 30 % / strat_nat 10 % off; 55/80 % on)
    ("SO2uptkbyTMIO2", ("State_Het",), lambda st: ref_so2uptk_tmio2(st)),
    ("SO2uptkbyH2O2", ("State_Het",), lambda st: ref_so2uptk_h2o2(st)),
    ("SO2uptkbyO3", ("State_Het",), lambda st: ref_so2uptk_o3(st)),
    ("SO2uptkbyNO2", ("State_Het",), lambda st: ref_so2uptk_no2(st)),
    ("SO2uptkbyCH2O", ("State_Het",), lambda st: ref_so2uptk_ch2o(st)),
]


class TestRecomputeVsFortran:
    """Schema evaluator == Fortran transcription at every sampled state."""

    @pytest.mark.parametrize("fname,raw,ref", RECOMPUTE_CASES,
                             ids=[c[0] + (f"-{i}" if i else "")
                                  for i, c in enumerate(RECOMPUTE_CASES)])
    @pytest.mark.parametrize("state_name", list(STATES))
    def test_k_matches_fortran(self, fname, raw, ref, state_name):
        params = lookup_function(fname, [], raw_args=raw)
        st = STATES[state_name]
        expected = ref(st)
        got = eval_uptake(params, st)
        # states where both branches are exactly 0 (gates) must agree too
        if expected == 0.0:
            assert got == 0.0
        else:
            # abs=0.0: approx's default 1e-12 abs tol would make sub-1e-12
            # comparisons vacuous (the hole that masked ClNO3uptkByH2O's
            # cloud gate in the halide suite, 2026-10-31)
            assert got == pytest.approx(expected, rel=1e-9, abs=0.0)


class TestEndToEndYaml:
    """A minimal KPP eqn converts to YAML carrying the het-params schema."""

    EQN = """
#ATOMS
H; O; N; C; Br; S;
#SPECIES
HO2; H2O; N2O5; HNO3; HBr; BrSALA; LVOC; LVOCOA; HMML; SOAIE;
SO2; H2O2; SO4; PSO4MP;
#EQUATIONS
HO2 = H2O :                    HO2uptk1stOrd( State_Het );
N2O5 + H2O = 2.000HNO3 :       N2O5uptkByH2O( State_Het );
HBr = BrSALA :                 HBrUptkBySALA( State_Het );
LVOC = LVOCOA :                VOCuptk1stOrd( SR_MW(ind_LVOC), 1.0_dp, State_Het );
HMML = 0.800SOAIE :            IEPOXuptk1stOrd( SR_MW(ind_HMML), .TRUE., State_Het );
SO2 + H2O2 = SO4 + PSO4MP :    SO2uptkbyH2O2( State_Het );
"""

    def test_het_params_in_written_yaml(self, tmp_path):
        from lark import Lark
        from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
        from kpp_cantera_converter.writer import CanteraYamlWriter
        from ruamel.yaml import YAML

        grammar = open("kpp_cantera_converter/KPP.lark").read()
        tree = Lark(grammar, parser="lalr", start="program").parse(self.EQN)
        cantera_dict = KPPtoCanteraDictTransformer(
            root_dir=".").process(tree, species_comments={}, reaction_comments={})
        writer = CanteraYamlWriter()
        yaml_str = writer.to_yaml(cantera_dict)
        out = tmp_path / "mini_het.yaml"
        out.write_text(yaml_str)

        yaml = YAML(typ="safe")  # ruamel only — PyYAML mangles NO→False
        data = yaml.load(open(out))
        by_eq = {r["equation"]: r for r in data["reactions"]}

        ho2 = by_eq["HO2 => H2O"]
        assert ho2["type"] == "gc-het-uptake"
        hp = ho2["het-params"]
        assert hp["function"] == "HO2uptk1stOrd"
        assert hp["mw"] == pytest.approx(33.01)
        assert hp["terms"][0]["gamma"] == {"ref": "gamma_HO2"}
        assert len(hp["terms"][0]["surfaces"]) == 12

        voc = by_eq["LVOC => LVOCOA"]
        assert voc["het-params"]["mw"] == pytest.approx(154.19)
        assert voc["het-params"]["terms"][0]["gamma"] == {"const": 1.0}

        hmml = by_eq["HMML => 0.8 SOAIE"]
        assert hmml["het-params"]["terms"][0]["gamma"]["do-scale"] is True

        n2o5 = by_eq["N2O5 + H2O => 2 HNO3"]
        assert n2o5["het-params"]["second-order"] == "H2O"
        assert n2o5["order"] == 2

        hbr = by_eq["HBr => BrSALA"]
        assert hbr["het-params"]["gates"] == ["troposphere"]
        assert hbr["het-params"]["terms"][0]["clear"] is True

        so2 = by_eq["SO2 + H2O2 => SO4 + PSO4MP"]
        assert so2["type"] == "gc-het-uptake"
        hp = so2["het-params"]
        assert hp["function"] == "SO2uptkbyH2O2"
        assert hp["gates"] == ["rh>=50"]
        assert hp["state-second-order"] == "H2O2"
        assert hp["kii-limiting"] == "educt"
        assert so2["order"] == 2  # gas educt stays in the equation
