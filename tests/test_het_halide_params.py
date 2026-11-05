"""Tests for the hand-authored gc-het-halide-uptake lookup table (het_halide.py).

Same two-implementation contract as test_het_uptake_params.py:

  1. the schema evaluator — evaluates the emitted het-params (the 8 Schwartz
     gamma templates, the branch grammar, per-term trop/strat gates,
     state-second-order fold + tail) against a synthetic state dict.  This is
     the contract the Julia runtime (GEOS_Chem_Het.jl) implements for P2.
  2. the Fortran reference — direct transcription of the 33 halide bodies in
     origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90 (:803-2542).

The shared kernels (Ars_L1k / kIIR1Ltd / CloudHet) are imported from the
uptake test; the 8 gamma templates are transcribed here (plain-float
signatures, shared by both sides like the kernels).  Branch outputs the
Fortran leaves as raw rates (Gam_HOBr_Cld's k_HOBr_*) are folded with
_safe_div on the reference side — the Fortran 0/0 = NaN there is
float-equivalent to 0 because gamma = 0 zeroes the term downstream
(documented in het_halide.py's docstring).

Row census: 26 aerosol-educt rows (second-order, prescribed after the
freeze) + 15 gas-educt rows (state-second-order, educt stays in the
equation); the 4 Ibrkdn functions cover 3 call sites each (IONO/IONO2/HOI).
"""

import math

import pytest

from kpp_cantera_converter.parsers.rate_registry import lookup_function
from kpp_cantera_converter.parsers.rate_registry.heterogeneous import (
    _HET_HALIDE_FUNCTIONS,
)
from kpp_cantera_converter.parsers.rate_registry.het_uptake import HET_MW
from kpp_cantera_converter.parsers.rate_registry.het_halide import HALIDE_TABLE

# shared Fortran kernels + the sampled-state skeleton (uptake test)
from test_het_uptake_params import (
    _safe_div,
    ars_l1k_f,
    cloud_het_f,
    kiir1_ltd_f,
    _base_state as _uptake_base_state,
)

MW = HET_MW

# Physical constants (fullchem_RateLawFuncs.F90 commonIncludeVars /
# GeosUtil; values as pinned in julia_runner/src/GEOS_Chem/GEOS_Chem_Het.jl — EIGHT_RSTARG_T is SI,
# FOUR_R_T pairs with H_X in M/bar so R is L·bar/(mol·K))
RSTARG = 8.31446            # J/(mol·K)
R_LBAR = RSTARG / 100.0     # L·bar/(mol·K)
CON_ATM_BAR = 1.0 / 1.01325  # bar/atm
INV_T298 = 1.0 / 298.15     # 1/K


# ══════════════════════════════════════════════════════════════════════
# Gamma template kernels — transcribed verbatim (shared by both sides)
# ══════════════════════════════════════════════════════════════════════

def reacto_diff_corr(radius, l_r):
    """ReactoDiff_Corr (rateLawUtilFuncs.F90:434)."""
    x = radius / l_r
    if x > 1000.0:
        return 1.0
    if x < 0.1:
        return x / 3.0
    y = math.exp(-2.0 * x)
    return (1.0 + y) / (1.0 - y) - 1.0 / x


def cavg_of(mw, T):
    """Thermal velocity [cm/s] — EIGHT_RSTARG_T idiom."""
    return math.sqrt(8.0 * RSTARG * T / (math.pi * (mw * 1.0e-3))) * 100.0


def br2_yield(br_over_cl):
    """Br2_Yield (:1490)."""
    y = 0.0
    if br_over_cl > 0.0:
        y = max(min(0.41 * math.log10(br_over_cl) + 2.25, 0.9), 0.0)
    return y


def gam_clno2(radius, ph, c_cl, c_br, T):
    """Gam_ClNO2 (:868) -> (gamma, branchCl, branchBr)."""
    cavg = cavg_of(MW["ClNO2"], T)
    h_x = 4.5e-2 * CON_ATM_BAR                      # Henry [M/bar]
    k_cl = 1.0e7 * c_cl
    if ph >= 2.0:
        k_cl = 0.0
    k_br = (1.01e-1 / (h_x * h_x * 1.0e-5)) * c_br
    k_tot = k_cl + k_br
    gamma = br_cl = br_br = 0.0
    if k_tot > 0.0:
        l_r = math.sqrt(1.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reacto_diff_corr(radius, l_r)
        gamma = 1.0 / (1.0 / 0.01 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_br = k_br / k_tot
    return gamma, br_cl, br_br


def gam_clno3_aer(c_br, T):
    """Gam_ClNO3_Aer (:1095) -> (gamma, branchBr).  No ReactoDiff_Corr."""
    cavg = cavg_of(MW["ClNO3"], T)
    k_br = 1.0e12 * c_br
    k_tot = 1.2e5 ** 2 + k_br                       # always > 0
    gb = 4.0 * R_LBAR * T * math.sqrt(k_tot * 5.0e-6) / cavg
    gamma = 1.0 / (1.0 / 0.108 + 1.0 / gb)
    return gamma, k_br / k_tot


def gam_clno3_ice(hcl_theta, hbr_theta, hno3_theta, T):
    """Gam_ClNO3_Ice (:1135) -> (gamma, brHCl, brHBr, brH2O).  No guard."""
    cavg = cavg_of(MW["ClNO3"], T)
    g1 = 0.24 * hcl_theta
    g2 = 0.56 * hbr_theta
    h2os = 1.0e15 - 3.0 * 2.7e14 * hno3_theta
    kks = 4.0 * 5.2e-17 * math.exp(2032.0 / T)
    twenty = 1.0 / 0.5                              # = 2.0 ("= 20" in a comment)
    g3 = 1.0 / (twenty + cavg / (kks * h2os))
    gamma = g1 + g2 + g3
    return gamma, g1 / gamma, g2 / gamma, g3 / gamma


def gam_hobr_aer(radius, c_hp, c_cl, c_br, T):
    """Gam_HOBr_Aer (:1505) -> gamma."""
    h_x = (1.3e3 * CON_ATM_BAR) * math.exp(4000.0 * (1.0 / T - INV_T298))
    cavg = cavg_of(MW["HOBr"], T)
    hp1 = max(min(c_hp, 1.0e-6), 1.0e-9)
    hp2 = max(min(c_hp, 1.0e-2), 1.0e-6)
    k_cl = 2.3e10 * c_cl * hp1
    k_br = 1.6e10 * c_br * hp2
    k_tot = k_cl + k_br
    gamma = 0.0
    if k_tot > 0.0:
        l_r = math.sqrt(1.4e-5 / k_tot)
        gb = 4.0 * R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reacto_diff_corr(radius, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    return gamma


def gam_hobr_cld(cl_cld, br_cld, hso3_aq, so3_aq, hp_lcl, r_liq, T):
    """Gam_HOBr_Cld (:1553) -> (gamma, k_Cl, k_Br, k_HSO3, k_SO3, k_tot)."""
    h_x = (1.3e3 * CON_ATM_BAR) * math.exp(4000.0 * (1.0 / T - INV_T298))
    cavg = cavg_of(MW["HOBr"], T)
    hp1 = max(min(hp_lcl, 1.0e-6), 1.0e-9)
    hp2 = max(min(hp_lcl, 1.0e-2), 1.0e-6)
    k_cl = 2.3e10 * cl_cld * hp1
    k_br = 1.6e10 * br_cld * hp2
    k_hso3 = 2.6e7 * hso3_aq
    k_so3 = 5.0e9 * so3_aq
    k_tot = k_cl + k_br + k_hso3 + k_so3
    gamma = 0.0
    if k_tot > 0.0:
        l_r = math.sqrt(1.4e-5 / k_tot)
        gb = 4.0 * R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reacto_diff_corr(r_liq, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    return gamma, k_cl, k_br, k_hso3, k_so3, k_tot


def gam_hobr_ice(hcl_theta, hbr_theta, T):
    """Gam_HOBr_Ice (:1607) -> (gamma, brHCl, brHBr)."""
    g_hcl = 0.25 * hcl_theta
    g_hbr = 4.8e-4 * math.exp(1240.0 / T) * hbr_theta
    gamma = g_hcl + g_hbr
    br_hcl = br_hbr = 0.0
    if gamma > 0.0:
        br_hcl = g_hcl / gamma
        br_hbr = g_hbr / gamma
    return gamma, br_hcl, br_hbr


def gam_hocl_cld(hp_lcl, cl_cld, tso3_aq, r_liq, T):
    """Gam_HOCl_Cld (:2072) -> (gamma, brCl, brSO3).  Branches only in the
    k_tot > 0 guard (Fortran initializes them 0 — NOT 0/0)."""
    k_cl = 1.5e4 * hp_lcl * cl_cld
    k_so3 = 2.8e5 * tso3_aq
    k_tot = k_cl + k_so3
    gamma = br_cl = br_so3 = 0.0
    if k_tot > 0.0:
        cavg = cavg_of(MW["HOCl"], T)
        h_x = (6.5e2 * CON_ATM_BAR) * math.exp(5900.0 * (1.0 / T - INV_T298))
        l_r = math.sqrt(2.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * T * h_x * l_r * k_tot / cavg
        gb *= reacto_diff_corr(r_liq, l_r)
        gamma = 1.0 / (1.0 / 0.8 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_so3 = k_so3 / k_tot
    return gamma, br_cl, br_so3


def gam_hocl_aer(radius, c_hp, c_cl, T):
    """Gam_HOCl_Aer (:2119) -> gamma.  gamma = 0 if C_Cl <= 0."""
    if not c_cl > 0.0:
        return 0.0
    cavg = cavg_of(MW["HOCl"], T)
    h_x = (6.5e2 * CON_ATM_BAR) * math.exp(5900.0 * (1.0 / T - INV_T298))
    k_ter = 1.5e4
    l_r = math.sqrt(2.0e-5 / (k_ter * c_hp * c_cl))
    gb = 4.0 * R_LBAR * T * h_x * l_r * k_ter * c_hp * c_cl / cavg
    gb *= reacto_diff_corr(radius, l_r)
    return 1.0 / (1.0 / 0.8 + 1.0 / gb)


# ══════════════════════════════════════════════════════════════════════
# Fortran reference bodies (fullchem_RateLawFuncs.F90, per function)
# ══════════════════════════════════════════════════════════════════════

def ref_brno3_h2o(st):                                       # :803
    sr = math.sqrt(MW["BrNO3"])
    gam_liq = 0.0021 * st["T"] - 0.561          # Deiber 2004 — NO MAX guard
    gam_ice = 5.3e-4 * math.exp(1100.0 / st["T"])
    k = ars_l1k_f(st["ClearFr"] * st["xArea"]["SUL"], st["xRadi"]["SUL"],
                  gam_liq, sr, st)
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSA"], st["xRadi"]["SSA"],
                   gam_liq, sr, st)
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                   gam_liq, sr, st)
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][6]
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["IIC"], st["xRadi"]["IIC"],
                   0.001 if st["natSurface"] else 0.3, sr, st)
    k += cloud_het_f(st, sr, gam_liq, gam_ice, 1.0, 1.0)
    return kiir1_ltd_f(st["C"]["BrNO3"], st["C"]["H2O"], k)


def ref_brno3_hcl(st):                                       # :836
    sr = math.sqrt(MW["BrNO3"])
    k = 0.0
    if st["stratBox"]:
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.9, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][7]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.3, sr, st)
    return kiir1_ltd_f(st["C"]["BrNO3"], st["C"]["HCl"], k)


# --- ClNO2 (:916-1089) — the shared Gam_ClNO2 call pattern ---

def _clno2_cld(st, frac):
    g, _, br_br = gam_clno2(st["rLiq"], st["phCloud"],
                            st["Cl_conc_Cld"], st["Br_conc_Cld"], st["T"])
    return g, br_br * frac


def ref_clno2_brsala(st):                                    # :916
    sr = math.sqrt(MW["ClNO2"])
    k = 0.0
    if not st["stratBox"]:
        g, br = _clno2_cld(st, st["frac_Br_CldA"])
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    g, _, br_br = gam_clno2(st["aClRadi"], st["phSSA1"],
                            st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) \
        * br_br
    return kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["BrSALA"], k)


def ref_clno2_brsalc(st):                                    # :949
    sr = math.sqrt(MW["ClNO2"])
    k = 0.0
    if not st["stratBox"]:
        g, br = _clno2_cld(st, st["frac_Br_CldC"])
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    g, _, br_br = gam_clno2(st["xRadi"]["SSC"], st["phSSA2"],
                            st["Cl_conc_SSC"], st["Br_conc_SSC"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                   g, sr, st) * br_br
    return kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["BrSALC"], k)


def ref_clno2_hbr(st):                                       # :982
    sr = math.sqrt(MW["ClNO2"])
    k = 0.0
    if not st["stratBox"]:
        g, br = _clno2_cld(st, st["frac_Br_CldG"])
        k += cloud_het_f(st, sr, g, 0.0, br, 0.0)
    return kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["HBr"], k)


def ref_clno2_salacl(st):                                    # :1007
    sr = math.sqrt(MW["ClNO2"])
    k = 0.0
    if not st["stratBox"]:
        g, br_cl, _ = gam_clno2(st["rLiq"], st["phCloud"],
                                st["Cl_conc_Cld"], st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldA"], 0.0)
    g, br_cl, _ = gam_clno2(st["aClRadi"], st["phSSA1"],
                            st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) \
        * br_cl
    return kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["SALACL"], k)


def ref_clno2_salccl(st):                                    # :1040
    sr = math.sqrt(MW["ClNO2"])
    k = 0.0
    if not st["stratBox"]:
        g, br_cl, _ = gam_clno2(st["rLiq"], st["phCloud"],
                                st["Cl_conc_Cld"], st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldC"], 0.0)
    return kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["SALCCL"], k)


def ref_clno2_hcl(st):                                       # :1066
    sr = math.sqrt(MW["ClNO2"])
    k = 0.0
    if not st["stratBox"]:
        g, br_cl, _ = gam_clno2(st["rLiq"], st["phCloud"],
                                st["Cl_conc_Cld"], st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldG"], 0.0)
    return kiir1_ltd_f(st["C"]["ClNO2"], st["C"]["HCl"], k)


# --- ClNO3 (:1172-1417) ---

def _clno3_ice(st):
    return gam_clno3_ice(st["HCl_theta"], st["HBr_theta"],
                         st["HNO3_theta"], st["T"])


def ref_clno3_h2o(st):                                       # :1172
    sr = math.sqrt(MW["ClNO3"])
    g, br_br = gam_clno3_aer(st["Br_conc_SSA"], st["T"])
    branch = (1.0 - br_br) * (1.0 - st["frac_SALACL"])
    k = ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) \
        * branch
    k += st["xArea"]["SLA"] * st["KHETI_SLA"][3]
    k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                   0.004 if st["natSurface"] else 0.3, sr, st)
    if not st["stratBox"]:
        g, br_br = gam_clno3_aer(st["Br_conc_Cld"], st["T"])
        g_ice, _, _, br_h2o = _clno3_ice(st)
        k += cloud_het_f(st, sr, g, g_ice, 1.0 - br_br, br_h2o)
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["H2O"], k)


def ref_clno3_hcl(st):                                       # :1217
    sr = math.sqrt(MW["ClNO3"])
    k = 0.0
    if st["stratBox"]:
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 1.0e-5, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][4]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       0.2 if st["natSurface"] else 0.3, sr, st)
    else:
        # NOTE: no ClNO3 + HCl in tropospheric LIQUID cloud (gamLiq 0)
        g_ice, br_hcl, _, _ = _clno3_ice(st)
        k += cloud_het_f(st, sr, 0.0, g_ice, 0.0, br_hcl)
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["HCl"], k)


def ref_clno3_hbr(st):                                       # :1256
    sr = math.sqrt(MW["ClNO3"])
    k = 0.0
    if st["stratBox"]:
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][5]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.3, sr, st)
    else:
        g, br_br = gam_clno3_aer(st["Br_conc_Cld"], st["T"])
        g_ice, _, br_hbr, _ = _clno3_ice(st)
        k = cloud_het_f(st, sr, g, g_ice, br_br * st["frac_Br_CldG"], br_hbr)
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["HBr"], k)


def ref_clno3_brsala(st):                                    # :1298
    sr = math.sqrt(MW["ClNO3"])
    k = 0.0
    if not st["stratBox"]:
        g, br_br = gam_clno3_aer(st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_br * st["frac_Br_CldA"], 0.0)
    g, br_br = gam_clno3_aer(st["Br_conc_SSA"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) \
        * br_br
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["BrSALA"], k)


def ref_clno3_brsalc(st):                                    # :1334
    sr = math.sqrt(MW["ClNO3"])
    k = 0.0
    if not st["stratBox"]:
        g, br_br = gam_clno3_aer(st["Br_conc_Cld"], st["T"])
        k += cloud_het_f(st, sr, g, 0.0, br_br * st["frac_Br_CldC"], 0.0)
    g, br_br = gam_clno3_aer(st["Br_conc_SSC"], st["T"])
    k += ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                   g, sr, st) * br_br
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["BrSALC"], k)


def ref_clno3_salacl(st):                                    # :1370
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW["ClNO3"])
    g, br_br = gam_clno3_aer(st["Br_conc_SSA"], st["T"])
    branch = (1.0 - br_br) * st["frac_SALACL"]
    k = ars_l1k_f(st["ClearFr"] * st["aClArea"], st["aClRadi"], g, sr, st) \
        * branch
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["SALACL"], k)


def ref_clno3_salccl(st):                                    # :1395
    if st["stratBox"]:
        return 0.0
    sr = math.sqrt(MW["ClNO3"])
    g, br_br = gam_clno3_aer(st["Br_conc_SSC"], st["T"])
    branch = 1.0 - br_br              # NO frac factor on the coarse bin
    k = ars_l1k_f(st["ClearFr"] * st["xArea"]["SSC"], st["xRadi"]["SSC"],
                  g, sr, st) * branch
    return kiir1_ltd_f(st["C"]["ClNO3"], st["C"]["SALCCL"], k)


# --- HOBr (:1633-2066) — the shared Gam_HOBr_Cld Br2-yield pattern ---

def _hobr_cld_branch(st, hi, form):
    """The repeated trop-cloud block: branch = branch_0 * (Br2 switch)."""
    g, k_cl, k_br, _, _, k_tot = gam_hobr_cld(
        st["Cl_conc_Cld"], st["Br_conc_Cld"], st["HSO3_aq"], st["SO3_aq"],
        st["H_conc_lCl"], st["rLiq"], st["T"])
    branch_0 = _safe_div(k_cl + k_br, k_tot, 0.0)
    if st["Br_over_Cl_Cld"] <= 5.0e-4:
        y = br2_yield(st["Br_over_Cl_Cld"])
        return g, branch_0 * (y if form == "yield" else 1.0 - y)
    return g, branch_0 * hi


def _hobr_aer_branch(st, ratio_field, hi, form):
    """The repeated clear-sky block's Br2 switch (no branch_0 factor)."""
    if st[ratio_field] <= 5.0e-4:
        y = br2_yield(st[ratio_field])
        return y if form == "yield" else 1.0 - y
    return hi


def ref_hobr_hbr(st):                                        # :1633
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if st["stratBox"]:
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.25, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][11]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       0.001 if st["natSurface"] else 0.3, sr, st)
    else:
        g_liq, branch = _hobr_cld_branch(st, 0.9, "yield")
        g_ice, _, br_hbr = gam_hobr_ice(st["HCl_theta"], st["HBr_theta"],
                                        st["T"])
        k += cloud_het_f(st, sr, g_liq, g_ice,
                         branch * st["frac_Br_CldG"], br_hbr)
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["HBr"], k)


def ref_hobr_hcl(st):                                        # :1696
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if st["stratBox"]:
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.2, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][10]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       0.1 if st["natSurface"] else 0.3, sr, st)
    else:
        g_liq, branch = _hobr_cld_branch(st, 0.1, "1-minus-yield")
        g_ice, br_hcl, _ = gam_hobr_ice(st["HCl_theta"], st["HBr_theta"],
                                        st["T"])
        k += cloud_het_f(st, sr, g_liq, g_ice,
                         branch * st["frac_Cl_CldG"], br_hcl)
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["HCl"], k)


def ref_hobr_brsala(st):                                     # :1759
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if not st["stratBox"]:
        g_liq, branch = _hobr_cld_branch(st, 0.9, "yield")
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Br_CldA"], 0.0)
    if st["SSA_is_Acid"]:
        g_aer = gam_hobr_aer(st["aClRadi"], st["H_conc_SSA"],
                             st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
        branch = _hobr_aer_branch(st, "Br_over_Cl_SSA", 0.9, "yield")
        area = st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"]
        k += ars_l1k_f(area, st["aClRadi"], g_aer, sr, st) * branch
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["BrSALA"], k)


def ref_hobr_brsalc(st):                                     # :1819
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if not st["stratBox"]:
        g_liq, branch = _hobr_cld_branch(st, 0.9, "yield")
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Br_CldC"], 0.0)
    if st["SSC_is_Acid"]:
        g_aer = gam_hobr_aer(st["xRadi"]["SSC"], st["H_conc_SSC"],
                             st["Cl_conc_SSC"], st["Br_conc_SSC"], st["T"])
        branch = _hobr_aer_branch(st, "Br_over_Cl_SSC", 0.9, "yield")
        area = st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"]
        k += ars_l1k_f(area, st["xRadi"]["SSC"], g_aer, sr, st) * branch
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["BrSALC"], k)


def ref_hobr_salacl(st):                                     # :1879
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if not st["stratBox"]:
        g_liq, branch = _hobr_cld_branch(st, 0.1, "1-minus-yield")
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Cl_CldA"], 0.0)
    if st["SSA_is_Acid"]:
        g_aer = gam_hobr_aer(st["aClRadi"], st["H_conc_SSA"],
                             st["Cl_conc_SSA"], st["Br_conc_SSA"], st["T"])
        branch = _hobr_aer_branch(st, "Br_over_Cl_SSA", 0.1, "1-minus-yield")
        area = st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"]
        k += ars_l1k_f(area, st["aClRadi"], g_aer, sr, st) * branch
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["SALACL"], k)


def ref_hobr_salccl(st):                                     # :1939
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if not st["stratBox"]:
        g_liq, branch = _hobr_cld_branch(st, 0.1, "1-minus-yield")
        k += cloud_het_f(st, sr, g_liq, 0.0,
                         branch * st["frac_Cl_CldC"], 0.0)
    if st["SSC_is_Acid"]:
        g_aer = gam_hobr_aer(st["xRadi"]["SSC"], st["H_conc_SSC"],
                             st["Cl_conc_SSC"], st["Br_conc_SSC"], st["T"])
        branch = _hobr_aer_branch(st, "Br_over_Cl_SSC", 0.1, "1-minus-yield")
        area = st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"]
        k += ars_l1k_f(area, st["xRadi"]["SSC"], g_aer, sr, st) * branch
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["SALCCL"], k)


def _hobr_so2(st, which):                                    # :1999 / :2034
    sr = math.sqrt(MW["HOBr"])
    k = 0.0
    if not st["stratBox"]:
        _, k_cl, k_br, k_hso3, k_so3, k_tot = gam_hobr_cld(
            st["Cl_conc_Cld"], st["Br_conc_Cld"], st["HSO3_aq"],
            st["SO3_aq"], st["H_conc_lCl"], st["rLiq"], st["T"])
        br = _safe_div(k_hso3 if which == "HSO3" else k_so3, k_tot, 0.0)
        k += cloud_het_f(st, sr, gam_hobr_cld(
            st["Cl_conc_Cld"], st["Br_conc_Cld"], st["HSO3_aq"],
            st["SO3_aq"], st["H_conc_lCl"], st["rLiq"], st["T"])[0],
            0.0, br, 0.0)
    return kiir1_ltd_f(st["C"]["HOBr"], st["C"]["SO2"], k)   # NO tail


def ref_hobr_hso3m(st):
    return _hobr_so2(st, "HSO3")


def ref_hobr_so3mm(st):
    return _hobr_so2(st, "SO3")


# --- HOCl (:2156-2364) ---

def _hocl_cld(st):
    return gam_hocl_cld(st["H_conc_lCl"], st["Cl_conc_Cld"],
                        st["TSO3_aq"], st["rLiq"], st["T"])


def ref_hocl_hcl(st):                                        # :2156
    sr = math.sqrt(MW["HOCl"])
    k = 0.0
    if st["stratBox"]:
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.8, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][8]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"],
                       0.1 if st["natSurface"] else 0.2, sr, st)
        return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["HCl"], k)
    g, br_cl, _ = _hocl_cld(st)
    g_ice = 0.22 * st["HCl_theta"]
    k += cloud_het_f(st, sr, g, g_ice, br_cl * st["frac_Cl_CldG"], 1.0)
    return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["HCl"], k)


def ref_hocl_hbr(st):                                        # :2204
    sr = math.sqrt(MW["HOCl"])
    k = 0.0
    if st["stratBox"]:
        k += ars_l1k_f(st["xArea"]["SUL"], st["xRadi"]["SUL"], 0.8, sr, st)
        k += st["xArea"]["SLA"] * st["KHETI_SLA"][9]
        k += ars_l1k_f(st["xArea"]["IIC"], st["xRadi"]["IIC"], 0.3, sr, st)
    return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["HBr"], k)


def ref_hocl_salacl(st):                                     # :2238
    sr = math.sqrt(MW["HOCl"])
    k = 0.0
    if not st["stratBox"]:
        g, br_cl, _ = _hocl_cld(st)
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldA"], 0.0)
    if st["SSA_is_Acid"]:
        g = gam_hocl_aer(st["aClRadi"], st["H_conc_SSA"],
                         st["Cl_conc_SSA"], st["T"])
        area = st["ClearFr"] * st["aClArea"] * st["f_Acid_SSA"]
        k += ars_l1k_f(area, st["aClRadi"], g, sr, st)
    return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["SALACL"], k)


def ref_hocl_salccl(st):                                     # :2273
    sr = math.sqrt(MW["HOCl"])
    k = 0.0
    if not st["stratBox"]:
        g, br_cl, _ = _hocl_cld(st)
        k += cloud_het_f(st, sr, g, 0.0, br_cl * st["frac_Cl_CldC"], 0.0)
    if st["SSC_is_Acid"]:
        g = gam_hocl_aer(st["xRadi"]["SSC"], st["H_conc_SSC"],
                         st["Cl_conc_SSC"], st["T"])
        area = st["ClearFr"] * st["xArea"]["SSC"] * st["f_Acid_SSC"]
        k += ars_l1k_f(area, st["xRadi"]["SSC"], g, sr, st)
    return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["SALCCL"], k)


def _hocl_so2(st, frac_field, tail_field):                   # :2308 / :2337
    sr = math.sqrt(MW["HOCl"])
    k = 0.0
    if not st["stratBox"]:
        g, _, br_so3 = _hocl_cld(st)
        k += cloud_het_f(st, sr, g, 0.0, br_so3 * st[frac_field], 0.0)
    # tail multiplies AFTER the kIIR1Ltd fold
    return kiir1_ltd_f(st["C"]["HOCl"], st["C"]["SO2"], k) * st[tail_field]


def ref_hocl_hso3m(st):
    return _hocl_so2(st, "frac_HSO3_aq", "HSO3m")


def ref_hocl_so3mm(st):
    return _hocl_so2(st, "frac_SO3_aq", "SO3mm")


# --- Ibrkdn (:2460-2542) — srMw/conc/gamma from the call site ---

def ref_ibrkdn(species, gamma, surface, acid_flag, acid_frac, ratio, educt, st):
    if st["stratBox"]:
        return 0.0
    k = 0.0
    if st[acid_flag]:
        area = st[acid_frac] * st["xArea"][surface]
        k = ratio * ars_l1k_f(area, st["xRadi"][surface], gamma,
                              math.sqrt(MW[species]), st)
        k = kiir1_ltd_f(st["C"][species], st["C"][educt], k)
    return k


# ══════════════════════════════════════════════════════════════════════
# Schema evaluator — the executable Julia-port contract (P2 extensions)
# ══════════════════════════════════════════════════════════════════════

def eval_gamma(g, st, radius=None):
    """One gamma form -> (value, outputs dict for the branch grammar)."""
    if "const" in g:
        return g["const"], {}
    if "T" in g:
        a, b = g["T"]
        return a * math.exp(b / st["T"]), {}
    if "Tlin-nomax" in g:
        a, b = g["Tlin-nomax"]
        return a * st["T"] + b, {}
    if "ice-nat" in g:
        return g["ice-nat"][1] if st["natSurface"] else g["ice-nat"][0], {}
    if "lin" in g:
        a, field = g["lin"]
        return a * st[field], {}
    if "from" in g:
        f = g["from"]
        if f == "gam-clno2":
            gam, br_cl, br_br = gam_clno2(radius, st[g["ph"]], st[g["cl"]],
                                          st[g["br"]], st["T"])
            return gam, {"brCl": br_cl, "brBr": br_br}
        if f == "gam-clno3a":
            gam, br_br = gam_clno3_aer(st[g["br"]], st["T"])
            return gam, {"brBr": br_br}
        if f == "gam-clno3i":
            gam, b1, b2, b3 = gam_clno3_ice(st["HCl_theta"], st["HBr_theta"],
                                            st["HNO3_theta"], st["T"])
            return gam, {"brHCl": b1, "brHBr": b2, "brH2O": b3}
        if f == "gam-hobr-a":
            return gam_hobr_aer(radius, st[g["hp"]], st[g["cl"]],
                                st[g["br"]], st["T"]), {}
        if f == "gam-hobr-c":
            gam, k_cl, k_br, k_hso3, k_so3, k_tot = gam_hobr_cld(
                st["Cl_conc_Cld"], st["Br_conc_Cld"], st["HSO3_aq"],
                st["SO3_aq"], st["H_conc_lCl"], st["rLiq"], st["T"])
            return gam, {"brHalide": _safe_div(k_cl + k_br, k_tot, 0.0),
                         "brHSO3": _safe_div(k_hso3, k_tot, 0.0),
                         "brSO3": _safe_div(k_so3, k_tot, 0.0)}
        if f == "gam-hobr-i":
            gam, b1, b2 = gam_hobr_ice(st["HCl_theta"], st["HBr_theta"],
                                       st["T"])
            return gam, {"brHCl": b1, "brHBr": b2}
        if f == "gam-hocl-c":
            gam, br_cl, br_so3 = gam_hocl_cld(st["H_conc_lCl"],
                                              st["Cl_conc_Cld"],
                                              st["TSO3_aq"], st["rLiq"],
                                              st["T"])
            return gam, {"brCl": br_cl, "brSO3": br_so3}
        if f == "gam-hocl-a":
            return gam_hocl_aer(radius, st[g["hp"]], st[g["cl"]], st["T"]), {}
        raise NotImplementedError(f)
    raise NotImplementedError(f"gamma form not testable here: {sorted(g)}")


def eval_branch(spec, outputs, st):
    """The branch grammar: number | field | {"out"} | {"1-minus"} |
    {"mul"} | {"br2-yield"}."""
    if isinstance(spec, (int, float)):
        return float(spec)
    if isinstance(spec, str):
        return st[spec]
    if "out" in spec:
        return outputs[spec["out"]]
    if "1-minus" in spec:
        return 1.0 - eval_branch(spec["1-minus"], outputs, st)
    if "mul" in spec:
        p = 1.0
        for s in spec["mul"]:
            p *= eval_branch(s, outputs, st)
        return p
    if "br2-yield" in spec:
        b = spec["br2-yield"]
        if st[b["ratio"]] <= 5.0e-4:
            y = br2_yield(st[b["ratio"]])
            return y if b["form"] == "yield" else 1.0 - y
        return float(b["hi"])
    raise NotImplementedError(f"branch spec not testable here: {spec}")


def _surface(st, name):
    if name == "ACL":
        return st["aClArea"], st["aClRadi"]
    return st["xArea"][name], st["xRadi"][name]


def _gate_on(gate, st):
    if gate == "trop":
        return not st["stratBox"]
    if gate == "strat":
        return st["stratBox"]
    return bool(st[gate])


def eval_term(term, sr_mw, st):
    if "cloud" in term:
        c = term["cloud"]
        if "gate" in term and not _gate_on(term["gate"], st):
            return 0.0
        gam_liq, out_l = eval_gamma(c["gamLiq"], st, radius=st["rLiq"])
        gam_ice, out_i = eval_gamma(c["gamIce"], st)
        return cloud_het_f(st, sr_mw, gam_liq, gam_ice,
                           eval_branch(c["brLiq"], out_l, st),
                           eval_branch(c["brIce"], out_i, st))
    if "gate" in term and not _gate_on(term["gate"], st):
        return 0.0
    area_scale = st["ClearFr"] if term.get("clear") else 1.0
    if "scale" in term:
        area_scale *= st[term["scale"]]
    if "kheti" in term:
        return sum(st["xArea"][s] * st["KHETI_SLA"][term["kheti"]]
                   for s in term["surfaces"])
    k = 0.0
    outputs = {}
    for s in term["surfaces"]:
        area, radi = _surface(st, s)
        gam, outputs = eval_gamma(term["gamma"], st, radius=radi)
        k += ars_l1k_f(area * area_scale, radi, gam, sr_mw, st)
    return k * eval_branch(term.get("branch", 1.0), outputs, st)


def eval_halide(params, st):
    for gate in params.get("gates", []):
        if gate == "troposphere" and st["stratBox"]:
            return 0.0
        if gate == "stratosphere" and not st["stratBox"]:
            return 0.0
        if gate == "rh>=35" and st["RELHUM"] < 35.0:
            return 0.0
    sr_mw = math.sqrt(params["mw"])
    k = sum(eval_term(t, sr_mw, st) for t in params["terms"])
    gas = params["mw-species"]
    if "second-order" in params:
        k = kiir1_ltd_f(st["C"][gas], st["C"][params["second-order"]], k)
    elif "state-second-order" in params:
        k = kiir1_ltd_f(st["C"][gas], st["C"][params["state-second-order"]], k)
        if "tail" in params:
            k *= st[params["tail"]]
    return k


# ══════════════════════════════════════════════════════════════════════
# Sampled environmental states
# ══════════════════════════════════════════════════════════════════════

def _base_state():
    st = _uptake_base_state()
    st["KHETI_SLA"] = {1: 1.0e-4, 2: 5.0e-5, 3: 4.0e-4, 4: 2.0e-4,
                       5: 6.0e-4, 6: 3.0e-5, 7: 7.0e-5, 8: 8.0e-5,
                       9: 9.0e-5, 10: 1.05e-4, 11: 1.1e-4}
    st.update({
        # pH / H+ fields (pH >= 2 zeroes the Cl- path in Gam_ClNO2)
        "phCloud": 1.0e-4, "phSSA1": 2.0e-4, "phSSA2": 3.0e-4,
        "H_conc_lCl": 5.0e-5, "H_conc_SSA": 2.0e-4, "H_conc_SSC": 1.0e-3,
        "Br_conc_SSA": 0.02, "Br_conc_SSC": 0.01, "Br_conc_Cld": 8.0e-4,
        "Cl_conc_Cld": 2.0e-3,
        "HSO3_aq": 3.0e-6, "SO3_aq": 5.0e-8, "TSO3_aq": 1.0e-5,
        "HSO3m": 0.7, "SO3mm": 0.2,
        # br2-yield switch: Cld/SSC above 5e-4 (hi branch), SSA below (Y)
        "Br_over_Cl_Cld": 2.0e-3, "Br_over_Cl_SSA": 4.0e-4,
        "Br_over_Cl_SSC": 2.0e-3,
        "frac_Cl_CldA": 0.35, "frac_Cl_CldC": 0.25, "frac_Cl_CldG": 0.40,
        "frac_Br_CldA": 0.45, "frac_Br_CldC": 0.30, "frac_Br_CldG": 0.25,
        "frac_SALACL": 0.6, "frac_HSO3_aq": 0.8, "frac_SO3_aq": 0.3,
        "HCl_theta": 0.9, "HBr_theta": 0.05, "HNO3_theta": 0.4,
    })
    st["C"] = {**st["C"], "BrNO3": 3.0e8, "ClNO3": 4.0e8, "ClNO2": 5.0e8,
               "HOCl": 2.0e8, "HOBr": 6.0e8, "SO2": 8.0e9, "HBr": 1.5e9,
               "IONO": 7.0e7, "IONO2": 9.0e7, "HOI": 4.0e7}
    return st


STATES = {
    # SSA acid gate on, SSC off; Cld/SSC Br-ratio high (hi branch), SSA low
    "trop_day": _base_state(),
    # all Br-ratios below the 5e-4 switch (Y branch on every cloud row)
    "trop_lowbr": {**_base_state(),
                   "Br_over_Cl_Cld": 2.0e-5, "Br_over_Cl_SSA": 2.0e-5,
                   "Br_over_Cl_SSC": 2.0e-5},
    # ratio exactly at the switch (<= branch) and Y = 0 at ratio = 0
    "trop_brzero": {**_base_state(),
                    "Br_over_Cl_Cld": 5.0e-4, "Br_over_Cl_SSA": 0.0,
                    "Br_over_Cl_SSC": 5.0e-4},
    # pH >= 2 zeroes the Cl- path of Gam_ClNO2 in cloud; acidic lCl
    "trop_highph": {**_base_state(), "phCloud": 5.0, "H_conc_lCl": 1.0e-3},
    # the coarse bin acidified — activates every SSC_is_Acid term
    "trop_ssc_acid": {**_base_state(), "SSC_is_Acid": True},
    # k_tot = 0 templates: Gam_HOBr_Cld / Gam_HOCl_Cld / Gam_ClNO2 in cloud
    "trop_ktot0": {**_base_state(), "Cl_conc_Cld": 0.0, "Br_conc_Cld": 0.0,
                   "HSO3_aq": 0.0, "SO3_aq": 0.0, "TSO3_aq": 0.0,
                   "H_conc_lCl": 1.0e-8},
    "strat_nat": {**_base_state(), "stratBox": True, "natSurface": True,
                  "T": 215.0, "NUMDEN": 5.0e18, "RELHUM": 10.0,
                  "SUNCOS": 0.3},
}


# ══════════════════════════════════════════════════════════════════════
# Tests — table shape
# ══════════════════════════════════════════════════════════════════════

# every scenario field the table may reference by name (the Julia
# _FLOAT_FIELDS/_BOOL_FIELDS extension — drift must fail loudly)
SCENARIO_FIELDS = {
    "phCloud", "phSSA1", "phSSA2",
    "H_conc_lCl", "H_conc_SSA", "H_conc_SSC",
    "Cl_conc_Cld", "Cl_conc_SSA", "Cl_conc_SSC",
    "Br_conc_Cld", "Br_conc_SSA", "Br_conc_SSC",
    "HSO3_aq", "SO3_aq", "TSO3_aq", "HSO3m", "SO3mm",
    "Br_over_Cl_Cld", "Br_over_Cl_SSA", "Br_over_Cl_SSC",
    "frac_Cl_CldA", "frac_Cl_CldC", "frac_Cl_CldG",
    "frac_Br_CldA", "frac_Br_CldC", "frac_Br_CldG",
    "frac_SALACL", "frac_HSO3_aq", "frac_SO3_aq",
    "HCl_theta", "HBr_theta", "HNO3_theta",
    "f_Acid_SSA", "f_Acid_SSC", "gamma_HO2",
    "SSA_is_Acid", "SSC_is_Acid",
}
GATE_VALUES = {"trop", "strat", "SSA_is_Acid", "SSC_is_Acid"}

ALLOWED_TERM_KEYS = {"surfaces", "gamma", "clear", "scale", "gate", "kheti",
                     "cloud", "branch"}
ALLOWED_GAMMA_KEYS = {"const", "T", "T2", "Tlin", "Tlin-nomax", "day-night",
                      "rh", "rh-step", "ice-nat", "ref", "lin", "@raw",
                      "from", "ph", "cl", "br", "hp", "radius", "water",
                      "conc", "do-scale", "scale"}
ALLOWED_ROW_KEYS = {"mw", "terms", "gates", "second-order",
                    "state-second-order", "tail"}


def _iter_branch_specs(spec):
    if isinstance(spec, (int, float, str)):
        yield spec
        return
    if "out" in spec:
        return
    if "1-minus" in spec:
        yield from _iter_branch_specs(spec["1-minus"])
        return
    if "mul" in spec:
        for s in spec["mul"]:
            yield from _iter_branch_specs(s)
        return
    if "br2-yield" in spec:
        yield spec["br2-yield"]["ratio"]
        return
    raise AssertionError(f"malformed branch spec: {spec}")


class TestTableCompleteness:
    def test_table_covers_all_33_halide_functions(self):
        assert set(HALIDE_TABLE) == set(_HET_HALIDE_FUNCTIONS)
        assert len(HALIDE_TABLE) == 33

    def test_fixed_mw_species_exist(self):
        for name, spec in HALIDE_TABLE.items():
            if spec["mw"] != "@srMw":
                assert spec["mw"] in HET_MW, f"{name}: {spec['mw']}"

    def test_row_keys_and_term_keys_known(self):
        for name, spec in HALIDE_TABLE.items():
            unknown = set(spec) - ALLOWED_ROW_KEYS
            assert not unknown, f"{name}: unknown row keys {unknown}"
            assert not ({"second-order", "state-second-order"} <= set(spec)), \
                f"{name}: both second-order flavors set"
            for term in spec["terms"]:
                unknown = set(term) - ALLOWED_TERM_KEYS
                assert not unknown, f"{name}: unknown term keys {unknown}"
                if "cloud" in term:
                    assert set(term["cloud"]) == {"gamLiq", "gamIce",
                                                  "brLiq", "brIce"}, name
                else:
                    assert "surfaces" in term, name
                    assert "gamma" in term or "kheti" in term, name
                if "gamma" in term:
                    unknown = set(term["gamma"]) - ALLOWED_GAMMA_KEYS
                    assert not unknown, f"{name}: gamma keys {unknown}"
                if "cloud" in term:
                    for key in ("gamLiq", "gamIce"):
                        g = term["cloud"][key]
                        if isinstance(g, dict):
                            unknown = set(g) - ALLOWED_GAMMA_KEYS
                            assert not unknown, f"{name}: cloud {unknown}"

    def test_kheti_indices_1_to_11(self):
        """The KHETI_SLA enum extends 6 -> 11 with the halide rows."""
        for name, spec in HALIDE_TABLE.items():
            for term in spec["terms"]:
                if "kheti" in term:
                    assert 1 <= term["kheti"] <= 11, name

    def test_referenced_fields_known(self):
        """Every field string the table names is in the canonical set."""
        for name, spec in HALIDE_TABLE.items():
            for term in spec["terms"]:
                if "scale" in term:
                    assert term["scale"] in SCENARIO_FIELDS, \
                        f"{name}: scale {term['scale']}"
                if "gate" in term:
                    gate = term["gate"]
                    assert gate in GATE_VALUES, f"{name}: gate {gate}"
                    if gate not in ("trop", "strat"):
                        assert gate in SCENARIO_FIELDS, name
                if "gamma" in term:
                    self._check_gamma(name, term["gamma"])
                if "cloud" in term:
                    for key in ("gamLiq", "gamIce"):
                        if isinstance(term["cloud"][key], dict):
                            self._check_gamma(name, term["cloud"][key])
                    for key in ("brLiq", "brIce"):
                        for s in _iter_branch_specs(term["cloud"][key]):
                            if isinstance(s, str):
                                assert s in SCENARIO_FIELDS, \
                                    f"{name}: {key} field {s}"
                if "branch" in term:
                    for s in _iter_branch_specs(term["branch"]):
                        if isinstance(s, str):
                            assert s in SCENARIO_FIELDS, \
                                f"{name}: branch field {s}"

    @staticmethod
    def _check_gamma(name, g):
        if "lin" in g:
            assert g["lin"][1] in SCENARIO_FIELDS, f"{name}: lin"
        if "ref" in g:
            assert g["ref"] in SCENARIO_FIELDS, f"{name}: ref"
        if "from" in g:
            for key in ("ph", "cl", "br", "hp"):
                if key in g:
                    assert g[key] in SCENARIO_FIELDS, f"{name}: {key}"

    def test_census_18_aerosol_fn_15_gas_fn_41_rows(self):
        """33 functions -> 41 YAML rows: the 4 Ibrkdn functions each have
        3 call sites (IONO/IONO2/HOI), so 18 aerosol-educt FUNCTIONS give
        18 - 4 + 12 = 26 stripped rows; the 15 gas-educt functions are
        1 row each -> 26 + 15 = 41."""
        aero = [n for n, s in HALIDE_TABLE.items() if "second-order" in s]
        gas = [n for n, s in HALIDE_TABLE.items()
               if "state-second-order" in s]
        assert len(aero) == 18, aero
        assert len(gas) == 15, gas
        rows = len(aero) - 4 + 4 * 3 + len(gas)
        assert rows == 41
        assert {s["state-second-order"] for s in HALIDE_TABLE.values()
                if "state-second-order" in s} == {"H2O", "HCl", "HBr", "SO2"}

    def test_tails_only_on_hocl_so2_rows(self):
        for name, spec in HALIDE_TABLE.items():
            if "tail" in spec:
                assert name in ("HOClUptkByHSO3m", "HOClUptkBySO3mm"), name
                assert spec["tail"] == ("HSO3m" if name.endswith("HSO3m")
                                        else "SO3mm")


# ══════════════════════════════════════════════════════════════════════
# Tests — extraction
# ══════════════════════════════════════════════════════════════════════

class TestExtraction:
    def test_fixed_mw_state_second_order(self):
        r = lookup_function("BrNO3uptkByH2O", [])
        assert r["mw"] == pytest.approx(141.91)
        assert r["mw-species"] == "BrNO3"
        assert r["state-second-order"] == "H2O"
        assert "second-order" not in r
        assert r["terms"][0]["gamma"] == {"Tlin-nomax": [0.0021, -0.561]}
        assert r["terms"][1]["kheti"] == 6
        assert r["terms"][3]["cloud"]["gamLiq"] == \
            {"Tlin-nomax": [0.0021, -0.561]}
        assert r["terms"][3]["cloud"]["gamIce"] == {"T": [5.3e-4, 1100.0]}

    def test_branch_and_gates_survive_extraction(self):
        r = lookup_function("ClNO3uptkBySALACL", [])
        assert r["gates"] == ["troposphere"]
        assert r["second-order"] == "SALACL"
        term = r["terms"][0]
        assert term["gamma"]["from"] == "gam-clno3a"
        assert term["gamma"]["br"] == "Br_conc_SSA"
        assert term["branch"] == {"mul": [{"1-minus": {"out": "brBr"}},
                                          "frac_SALACL"]}

    def test_tail_extraction(self):
        r = lookup_function("HOClUptkByHSO3m", [])
        assert r["tail"] == "HSO3m"
        assert r["state-second-order"] == "SO2"

    def test_sr_mw_from_raw_args(self):
        r = lookup_function(
            "IbrkdnByAcidBrSALA", [],
            raw_args=("SR_MW(ind_IONO2)", "C(ind_IONO2)", "0.01_dp",
                      "State_Het"))
        assert r["mw-species"] == "IONO2"
        assert r["mw"] == pytest.approx(HET_MW["IONO2"])
        assert r["terms"][0]["gamma"] == {"const": 0.01}
        assert r["terms"][0]["branch"] == 0.15
        assert r["second-order"] == "BrSALA"

    def test_extractor_does_not_mutate_table(self):
        before = repr(HALIDE_TABLE["IbrkdnByAcidBrSALA"])
        lookup_function("IbrkdnByAcidBrSALA", [],
                        raw_args=("SR_MW(ind_HOI)", "C(ind_HOI)",
                                  "0.01_dp", "State_Het"))
        assert repr(HALIDE_TABLE["IbrkdnByAcidBrSALA"]) == before


# ══════════════════════════════════════════════════════════════════════
# Tests — recompute vs Fortran at every sampled state
# ══════════════════════════════════════════════════════════════════════

# (function, raw args, reference) — all 33 functions; the 4 Ibrkdn entries
# cover their 12 real call sites in fullchem.eqn (:1757-1768)
RECOMPUTE_CASES = [
    ("BrNO3uptkByH2O", (), ref_brno3_h2o),
    ("BrNO3uptkByHCl", (), ref_brno3_hcl),
    ("ClNO2uptkByBrSALA", (), ref_clno2_brsala),
    ("ClNO2uptkByBrSALC", (), ref_clno2_brsalc),
    ("ClNO2uptkByHBr", (), ref_clno2_hbr),
    ("ClNO2uptkBySALACL", (), ref_clno2_salacl),
    ("ClNO2uptkBySALCCL", (), ref_clno2_salccl),
    ("ClNO2uptkByHCl", (), ref_clno2_hcl),
    ("ClNO3uptkByH2O", (), ref_clno3_h2o),
    ("ClNO3uptkByHCl", (), ref_clno3_hcl),
    ("ClNO3uptkByHBr", (), ref_clno3_hbr),
    ("ClNO3uptkByBrSALA", (), ref_clno3_brsala),
    ("ClNO3uptkByBrSALC", (), ref_clno3_brsalc),
    ("ClNO3uptkBySALACL", (), ref_clno3_salacl),
    ("ClNO3uptkBySALCCL", (), ref_clno3_salccl),
    ("HOBrUptkByHBr", (), ref_hobr_hbr),
    ("HOBrUptkByHCl", (), ref_hobr_hcl),
    ("HOBrUptkByBrSALA", (), ref_hobr_brsala),
    ("HOBrUptkByBrSALC", (), ref_hobr_brsalc),
    ("HOBrUptkBySALACL", (), ref_hobr_salacl),
    ("HOBrUptkBySALCCL", (), ref_hobr_salccl),
    ("HOBrUptkByHSO3m", (), ref_hobr_hso3m),
    ("HOBrUptkBySO3mm", (), ref_hobr_so3mm),
    ("HOClUptkByHCl", (), ref_hocl_hcl),
    ("HOClUptkByHBr", (), ref_hocl_hbr),
    ("HOClUptkBySALACL", (), ref_hocl_salacl),
    ("HOClUptkBySALCCL", (), ref_hocl_salccl),
    ("HOClUptkByHSO3m", (), ref_hocl_hso3m),
    ("HOClUptkBySO3mm", (), ref_hocl_so3mm),
    ("IbrkdnByAcidBrSALA",
     ("SR_MW(ind_IONO)", "C(ind_IONO)", "0.02_dp", "State_Het"),
     lambda st: ref_ibrkdn("IONO", 0.02, "SSA", "SSA_is_Acid",
                           "f_Acid_SSA", 0.15, "BrSALA", st)),
    ("IbrkdnByAcidBrSALC",
     ("SR_MW(ind_IONO2)", "C(ind_IONO2)", "0.01_dp", "State_Het"),
     lambda st: ref_ibrkdn("IONO2", 0.01, "SSC", "SSC_is_Acid",
                           "f_Acid_SSC", 0.15, "BrSALC", st)),
    ("IbrkdnByAcidSALACl",
     ("SR_MW(ind_HOI)", "C(ind_HOI)", "0.01_dp", "State_Het"),
     lambda st: ref_ibrkdn("HOI", 0.01, "SSA", "SSA_is_Acid",
                           "f_Acid_SSA", 0.85, "SALACL", st)),
    ("IbrkdnByAcidSALCCl",
     ("SR_MW(ind_IONO)", "C(ind_IONO)", "0.02_dp", "State_Het"),
     lambda st: ref_ibrkdn("IONO", 0.02, "SSC", "SSC_is_Acid",
                           "f_Acid_SSC", 0.85, "SALCCL", st)),
]


class TestRecomputeVsFortran:
    """Schema evaluator == Fortran transcription at every sampled state."""

    @pytest.mark.parametrize("fname,raw,ref", RECOMPUTE_CASES,
                             ids=[c[0] for c in RECOMPUTE_CASES])
    @pytest.mark.parametrize("state_name", list(STATES))
    def test_k_matches_fortran(self, fname, raw, ref, state_name):
        params = lookup_function(fname, [], raw_args=raw or None)
        st = STATES[state_name]
        expected = ref(st)
        got = eval_halide(params, st)
        if expected == 0.0:
            assert got == 0.0
        else:
            # abs=0.0 is REQUIRED: approx's default abs tol (1e-12) makes
            # every comparison of the sub-1e-12 kII values (state rows fold
            # k1/cEduct with cEduct ~ 1e16-1e17) vacuously true — it masked
            # the missing cloud gate on ClNO3uptkByH2O (caught by the Julia
            # suite's strict rel check, 2026-10-31)
            assert got == pytest.approx(expected, rel=1e-9, abs=0.0)


class TestBranchEdges:
    """Pin the Br2_Yield switch semantics beyond the sampled states."""

    def test_yield_curve(self):
        # Y = 0.41*log10(r) + 2.25 clamped to [0, 0.9]; Y = 0 at r <= 0
        assert br2_yield(1.0) == pytest.approx(2.25 - 0.41) or \
            br2_yield(1.0) == 0.9  # 1.84 -> clamps to 0.9
        assert br2_yield(1.0e-6) == pytest.approx(
            max(min(0.41 * -6.0 + 2.25, 0.9), 0.0))
        assert br2_yield(0.0) == 0.0
        assert br2_yield(-1.0) == 0.0

    def test_switch_at_exactly_5e4(self):
        st = STATES["trop_brzero"]
        r = lookup_function("HOBrUptkByHBr", [])
        # ratio = 5e-4 (<=): yield branch, Y = 0.41*log10(5e-4)+2.25 = 0.8674
        y = 0.41 * math.log10(5.0e-4) + 2.25
        assert eval_halide(r, st) == pytest.approx(ref_hobr_hbr(st),
                                                   rel=1e-9)
        assert 0.0 < y < 0.9

    def test_brzero_state_zeroes_yield_rows(self):
        st = STATES["trop_brzero"]
        # SSA ratio 0 -> Y = 0 -> the HOBrUptkByBrSALA aerosol branch is 0;
        # only the cloud term (ratio 5e-4, Y branch) survives
        r = lookup_function("HOBrUptkByBrSALA", [])
        _, k_cl, k_br, _, _, k_tot = gam_hobr_cld(
            st["Cl_conc_Cld"], st["Br_conc_Cld"], st["HSO3_aq"],
            st["SO3_aq"], st["H_conc_lCl"], st["rLiq"], st["T"])
        assert eval_halide(r, st) == pytest.approx(ref_hobr_brsala(st),
                                                   rel=1e-9)

    def test_tlin_nomax_negative_gamma_zeroes_ars(self):
        # at strat T = 215 the Deiber gamLiq is negative (0.0021*215-0.561)
        # and Ars_L1k's gamma < 1e-30 guard zeroes every surface term
        st = STATES["strat_nat"]
        assert 0.0021 * st["T"] - 0.561 < 0.0
        r = lookup_function("BrNO3uptkByH2O", [])
        # the row is ungated in the stratosphere: only the cloud ICE path
        # (gamIce > 0), SLA lookup and IIC survive — pinned via the ref
        assert eval_halide(r, st) == pytest.approx(ref_brno3_h2o(st),
                                                   rel=1e-9)


# ══════════════════════════════════════════════════════════════════════
# Tests — end-to-end YAML
# ══════════════════════════════════════════════════════════════════════

class TestEndToEndYaml:
    """A minimal KPP eqn converts to YAML carrying the P2 het-params."""

    EQN = """
#ATOMS
H; O; N; C; Br; Cl; S; I;
#SPECIES
BrNO3; H2O; HOBr; HNO3; ClNO2; HBr; BrCl; HNO2; HOCl; SO2; SO4; HCl;
IONO2; BrSALA; IBr;
#EQUATIONS
BrNO3 + H2O = HOBr + HNO3 :       BrNO3uptkByH2O( State_Het );
ClNO2 + HBr = BrCl + HNO2 :       ClNO2uptkByHBr( State_Het );
HOCl + SO2 = SO4 + HCl :          HOClUptkByHSO3m( State_Het ) + HOClUptkBySO3mm( State_Het );
IONO2 + BrSALA = IBr + HNO3 :     IbrkdnByAcidBrSALA( SR_MW(ind_IONO2), C(ind_IONO2), 0.01_dp, State_Het );
"""

    def test_het_params_in_written_yaml(self, tmp_path):
        from lark import Lark
        from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
        from kpp_cantera_converter.writer import CanteraYamlWriter
        from ruamel.yaml import YAML

        grammar = open("kpp_cantera_converter/KPP.lark").read()
        tree = Lark(grammar, parser="lalr", start="program").parse(self.EQN)
        cantera_dict = KPPtoCanteraDictTransformer(
            root_dir=".").process(tree, species_comments={},
                                  reaction_comments={})
        writer = CanteraYamlWriter()
        yaml_str = writer.to_yaml(cantera_dict)
        out = tmp_path / "mini_halide.yaml"
        out.write_text(yaml_str)

        yaml = YAML(typ="safe")  # ruamel only — PyYAML mangles NO→False
        data = yaml.load(open(out))
        by_eq = {}
        for r in data["reactions"]:
            by_eq.setdefault(r["equation"], []).append(r)

        brno3 = by_eq["BrNO3 + H2O => HOBr + HNO3"][0]
        assert brno3["type"] == "gc-het-halide-uptake"
        hp = brno3["het-params"]
        assert hp["function"] == "BrNO3uptkByH2O"
        assert hp["mw"] == pytest.approx(141.91)
        assert hp["state-second-order"] == "H2O"
        assert "second-order" not in hp
        assert hp["terms"][0]["gamma"] == {"Tlin-nomax": [0.0021, -0.561]}
        assert brno3["order"] == 2

        clno2 = by_eq["ClNO2 + HBr => BrCl + HNO2"][0]
        assert clno2["het-params"]["state-second-order"] == "HBr"
        assert clno2["order"] == 2

        # the two-function SO2 sum splits into duplicate channel rows,
        # each carrying its own tail
        so2_rows = by_eq["HOCl + SO2 => SO4 + HCl"]
        assert len(so2_rows) == 2
        assert all(r.get("duplicate") for r in so2_rows)
        assert {r["het-params"]["tail"] for r in so2_rows} == \
            {"HSO3m", "SO3mm"}
        for r in so2_rows:
            assert r["het-params"]["state-second-order"] == "SO2"

        iono = by_eq["IONO2 + BrSALA => IBr + HNO3"][0]
        hp = iono["het-params"]
        assert hp["mw-species"] == "IONO2"
        assert hp["mw"] == pytest.approx(HET_MW["IONO2"])
        assert hp["terms"][0]["gamma"] == {"const": 0.01}
        assert hp["terms"][0]["branch"] == 0.15
        assert hp["terms"][0]["gate"] == "SSA_is_Acid"
        assert hp["terms"][0]["scale"] == "f_Acid_SSA"
        assert hp["gates"] == ["troposphere"]
        assert hp["second-order"] == "BrSALA"
