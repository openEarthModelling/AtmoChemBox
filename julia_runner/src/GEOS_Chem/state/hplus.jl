# ═════════════════════════════════════════════════════════════════════════════
# GET_HPLUS's OWN equilibrium constants — SCF:2194-2199 (SO2), :1909-1916
# (CO2), :2470-2473 (HNO3), :2719-2722 (NH3), :2601-2604 (HCl), :2864-2867
# (HCOOH), :3014-3017 (CH3COOH), :3146-3155 (CaCO3), :1721-1723 (water).
# SCF repeats one PARAMETER block per function; Julia defines each family
# once.  Temperature form throughout: exp(D·(1/T − 1/298)) — Tref 298.
#
# ★ TWO CONSTANT SETS, NEVER UNIFIED: these are deliberately DIFFERENT from
# the AQCHEM_SO2 set already in state/aq_chain.jl (`_kcl_chain`: Ks2 =
# 6.31e-8 with B 5.05, HCSO2 = 1.22 with 10.55, Tref 298.15, the
# (298.15/T − 1) form).  The Fortran itself carries two sets — GET_HPLUS vs
# AQCHEM_SO2 — and the Julia seam mirrors that split: do NOT share, alias,
# or deduplicate these with aq_chain.jl's locals.  Unifying them would
# silently shift the pH root and break Task 4's 1e-5 gate through K_CLD(5)
# ∝ 1/h.  (aq_chain.jl's same-named Ks1/Ks2/HCSO2 are function-LOCAL and
# keep shadowing these — its behavior is untouched.)
# ═════════════════════════════════════════════════════════════════════════════

# CO2 dissociation constants — SCF:1909-1916 (kCO21/dkCO21/kCO22/dkCO22,
# and CaCO3_PRECIP :3146-3153 carries the same block)
const Kc1    = 4.3e-7
const Kc2    = 4.68e-11
const DhrKc1 = -1000.0
const DhrKc2 = -1760.0
const Hco2   = 3.4e-2
const Dhco2  = 2.44e3
const CO2_VV = 390.0e-6          # CO2 mixing ratio [v/v] — SCF:1916

# SO2 dissociation constants — SCF:2194-2199 (kSO21/dkSO21/kSO22/dkSO22)
const Ks1      = 1.3e-2
const Ks2      = 6.6e-8          # ★ ≠ aq_chain.jl's 6.31e-8 (AQCHEM set)
const Hso2     = 1.23            # ★ ≠ aq_chain.jl's HCSO2 = 1.22
const Dhso2    = 3.14e3          # ★ ≠ aq_chain.jl's 10.55 (298.15-form B)
const DhrKso21 = 1960.0
const DhrKso22 = 1500.0

# HNO3 dissociation constants — SCF:2470-2473 (kHNO3/dkHNO3)
const Kn1    = 15.4
const Hhno3  = 2.1e5
const Dhhno3 = 0.0
const DhrKn1 = 8700.0

# NH3 dissociation constants — SCF:2719-2722 (kNH3/dkNH3)
const Ka1    = 1.7e-5
const Hnh3   = 60.0
const Dhnh3  = 4200.0
const DhrKa1 = -450.0

# HCl dissociation constants — SCF:2601-2604 (kHCl/dkHCl)
const Kcl    = 1.74e6
const Hcl    = 1.5e3
const Dhcl   = 2.3e3
const DhrKcl = 6900.0

# HCOOH dissociation constants — SCF:2864-2867 (kFA/dkFA)
const Kformate = 1.8e-4
const Hfa      = 8800.0
const Dhfa     = 6100.0
const DhrKfa   = 151.0

# CH3COOH dissociation constants — SCF:3014-3017 (kAA/dkAA)
const Kacetate = 1.75e-5
const Haa      = 4100.0
const Dhaa     = 6200.0
const DhrKaa   = 50.0

# CaCO3 solubility — SCF:3154-3155 (CaCO3_PRECIP only)
const Ksp    = 3.3e-9
const DhrKsp = -1200.0

# water dissociation + Newton controls — SCF:1721-1723 (GET_HPLUS), and the
# initial-guess constant HPLUS_45 = pH 4.5 — SCF:931 (the sole call site
# passes it as iHPLUS, :1253-1254)
const Kw     = 1.0e-14
const DhrKw  = -6710.0
const MINVAL_PH = 0.01           # |ΔpH| convergence criterion — SCF:1723
const HPLUS_45  = 3.16227766016837953e-5

"""    kCO21(P, T, LWC, HPLUS) -> [HCO3⁻] [M]

SCF:1890-1939 verbatim (constants :1909-1916).  R = 0.08205 atm·L/(mol·K)
is SCF's own literal in every k-function (the same value as AQCHEM_SO2's
local R at :3272)."""
function kCO21(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64)
    Hco2_T = Hco2 * exp(Dhco2 * ((1.0 / T) - (1.0 / 298.0)))
    Kc1_T = Kc1 * exp(DhrKc1 * ((1.0 / T) - (1.0 / 298.0)))
    Kc2_T = Kc2 * exp(DhrKc2 * ((1.0 / T) - (1.0 / 298.0)))
    Hco2eff = Hco2_T * (1.0 + (Kc1_T / HPLUS) + ((Kc1_T * Kc2_T) / (HPLUS * HPLUS)))
    xCO2 = 1.0 / (1.0 + (Hco2eff * 0.08205 * T * LWC))
    pCO2 = CO2_VV * P * xCO2
    return Hco2_T / HPLUS * Kc1_T * pCO2          # SCF:1937
end

"""    dkCO21(P, T, LWC, HPLUS) -> d[HCO3⁻]/d[H⁺]

SCF:1953-2018 verbatim (the 2019 closed-form derivative, :2011-2016)."""
function dkCO21(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64)
    Hco2_T = Hco2 * exp(Dhco2 * ((1.0 / T) - (1.0 / 298.0)))
    Kc1_T = Kc1 * exp(DhrKc1 * ((1.0 / T) - (1.0 / 298.0)))
    Kc2_T = Kc2 * exp(DhrKc2 * ((1.0 / T) - (1.0 / 298.0)))
    return Kc1_T * Hco2_T * CO2_VV * P *
           (Kc1_T * Kc2_T * Hco2_T * 0.08205 * T * LWC -
            Hco2_T * 0.08205 * T * LWC * HPLUS * HPLUS - HPLUS * HPLUS) /
           (Kc1_T * Kc2_T * Hco2_T * 0.08205 * T * LWC +
            Kc1_T * Hco2_T * 0.08205 * T * LWC * HPLUS +
            Hco2_T * 0.08205 * T * LWC * HPLUS * HPLUS + HPLUS * HPLUS)^2
end

"""    kCO22(P, T, LWC, HPLUS) -> [CO3²⁻] [M] — SCF:2033-2082 verbatim."""
function kCO22(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64)
    Hco2_T = Hco2 * exp(Dhco2 * ((1.0 / T) - (1.0 / 298.0)))
    Kc1_T = Kc1 * exp(DhrKc1 * ((1.0 / T) - (1.0 / 298.0)))
    Kc2_T = Kc2 * exp(DhrKc2 * ((1.0 / T) - (1.0 / 298.0)))
    Hco2eff = Hco2_T * (1.0 + (Kc1_T / HPLUS) + ((Kc1_T * Kc2_T) / (HPLUS * HPLUS)))
    xCO2 = 1.0 / (1.0 + (Hco2eff * 0.08205 * T * LWC))
    pCO2 = CO2_VV * P * xCO2
    return Kc1_T * Kc2_T * Hco2_T / HPLUS / HPLUS * pCO2   # SCF:2080
end

"""    dkCO22(P, T, LWC, HPLUS) -> d[CO3²⁻]/d[H⁺]

SCF:2097-2161 verbatim (the 2019 closed-form derivative, :2153-2159)."""
function dkCO22(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64)
    Hco2_T = Hco2 * exp(Dhco2 * ((1.0 / T) - (1.0 / 298.0)))
    Kc1_T = Kc1 * exp(DhrKc1 * ((1.0 / T) - (1.0 / 298.0)))
    Kc2_T = Kc2 * exp(DhrKc2 * ((1.0 / T) - (1.0 / 298.0)))
    return -1.0 * Kc1_T * Kc2_T * Hco2_T * CO2_VV * P *
           (Kc1_T * Hco2_T * 0.08205 * T * LWC +
            2.0 * Hco2_T * 0.08205 * T * LWC * HPLUS + 2.0 * HPLUS) /
           (Kc1_T * Kc2_T * Hco2_T * 0.08205 * T * LWC +
            Kc1_T * Hco2_T * 0.08205 * T * LWC * HPLUS +
            Hco2_T * 0.08205 * T * LWC * HPLUS * HPLUS + HPLUS * HPLUS)^2
end

"""    kSO21(P, T, LWC, HPLUS, SO2) -> [HSO3⁻] [M]

SCF:2175-2222 verbatim — the ★ GET_HPLUS-own SO2 set (:2194-2199: Ks1 =
1.3e-2/Dhr 1960, Ks2 = 6.6e-8/Dhr 1500, Hso2 = 1.23/Dh 3.14e3), NOT
aq_chain.jl's AQCHEM_SO2 set (see the constants block above)."""
function kSO21(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, SO2::Float64)
    Hso2_T = Hso2 * exp(Dhso2 * ((1.0 / T) - (1.0 / 298.0)))
    Ks1_T = Ks1 * exp(DhrKso21 * ((1.0 / T) - (1.0 / 298.0)))
    Ks2_T = Ks2 * exp(DhrKso22 * ((1.0 / T) - (1.0 / 298.0)))
    Hso2eff = Hso2_T * (1.0 + (Ks1_T / HPLUS) + ((Ks1_T * Ks2_T) / (HPLUS * HPLUS)))
    xSO2 = 1.0 / (1.0 + (Hso2eff * 0.08205 * T * LWC))
    pSO2 = SO2 * P * xSO2
    return Hso2_T * Ks1_T * pSO2 / HPLUS         # SCF:2220
end

"""    dkSO21(P, T, LWC, HPLUS, SO2) -> d[HSO3⁻]/d[H⁺]

SCF:2237-2300 verbatim (the 2019 closed-form derivative, :2293-2298)."""
function dkSO21(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, SO2::Float64)
    Hso2_T = Hso2 * exp(Dhso2 * ((1.0 / T) - (1.0 / 298.0)))
    Ks1_T = Ks1 * exp(DhrKso21 * ((1.0 / T) - (1.0 / 298.0)))
    Ks2_T = Ks2 * exp(DhrKso22 * ((1.0 / T) - (1.0 / 298.0)))
    return Ks1_T * Hso2_T * SO2 * P *
           (Ks1_T * Ks2_T * Hso2_T * 0.08205 * T * LWC -
            Hso2_T * 0.08205 * T * LWC * HPLUS * HPLUS - HPLUS * HPLUS) /
           (Ks1_T * Ks2_T * Hso2_T * 0.08205 * T * LWC +
            Ks1_T * Hso2_T * 0.08205 * T * LWC * HPLUS +
            Hso2_T * 0.08205 * T * LWC * HPLUS * HPLUS + HPLUS * HPLUS)^2
end

"""    kSO22(P, T, LWC, HPLUS, SO2) -> [SO3²⁻] [M] — SCF:2315-2362 verbatim."""
function kSO22(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, SO2::Float64)
    Hso2_T = Hso2 * exp(Dhso2 * ((1.0 / T) - (1.0 / 298.0)))
    Ks1_T = Ks1 * exp(DhrKso21 * ((1.0 / T) - (1.0 / 298.0)))
    Ks2_T = Ks2 * exp(DhrKso22 * ((1.0 / T) - (1.0 / 298.0)))
    Hso2eff = Hso2_T * (1.0 + (Ks1_T / HPLUS) + ((Ks1_T * Ks2_T) / (HPLUS * HPLUS)))
    xSO2 = 1.0 / (1.0 + (Hso2eff * 0.08205 * T * LWC))
    pSO2 = SO2 * P * xSO2
    return Ks1_T * Ks2_T * Hso2_T / HPLUS / HPLUS * pSO2   # SCF:2360
end

"""    dkSO22(P, T, LWC, HPLUS, SO2) -> d[SO3²⁻]/d[H⁺]

SCF:2377-2437 verbatim (the 2019 closed-form derivative, :2429-2435)."""
function dkSO22(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, SO2::Float64)
    Hso2_T = Hso2 * exp(Dhso2 * ((1.0 / T) - (1.0 / 298.0)))
    Ks1_T = Ks1 * exp(DhrKso21 * ((1.0 / T) - (1.0 / 298.0)))
    Ks2_T = Ks2 * exp(DhrKso22 * ((1.0 / T) - (1.0 / 298.0)))
    return -1.0 * Ks1_T * Ks2_T * Hso2_T * SO2 * P *
           (Ks1_T * Hso2_T * 0.08205 * T * LWC +
            2.0 * Hso2_T * 0.08205 * T * LWC * HPLUS + 2.0 * HPLUS) /
           (Ks1_T * Ks2_T * Hso2_T * 0.08205 * T * LWC +
            Ks1_T * Hso2_T * 0.08205 * T * LWC * HPLUS +
            Hso2_T * 0.08205 * T * LWC * HPLUS * HPLUS + HPLUS * HPLUS)^2
end

"""    kHNO3(P, T, LWC, HPLUS, HNO3) -> [NO3⁻] [M] — SCF:2451-2499 verbatim
(Dhhno3 = 0, so Hhno3_T = Hhno3 at every T)."""
function kHNO3(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, HNO3::Float64)
    Hhno3_T = Hhno3 * exp(Dhhno3 * ((1.0 / T) - (1.0 / 298.0)))
    Kn1_T = Kn1 * exp(DhrKn1 * ((1.0 / T) - (1.0 / 298.0)))
    Hhno3eff = Hhno3_T * (1.0 + (Kn1_T / HPLUS))
    xHNO3 = 1.0 / (1.0 + (Hhno3eff * 0.08205 * T * LWC))
    pHNO3 = HNO3 * P * xHNO3
    return Hhno3_T * Kn1_T * pHNO3 / HPLUS        # SCF:2497
end

"""    dkHNO3(P, T, LWC, HPLUS, HNO3) -> d[NO3⁻]/d[H⁺]

SCF:2514-2568 verbatim (the 2019 closed-form derivative, :2562-2566)."""
function dkHNO3(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, HNO3::Float64)
    Hhno3_T = Hhno3 * exp(Dhhno3 * ((1.0 / T) - (1.0 / 298.0)))
    Kn1_T = Kn1 * exp(DhrKn1 * ((1.0 / T) - (1.0 / 298.0)))
    return -1.0 * Kn1_T * Hhno3_T * HNO3 * P *
           (1.0 + Hhno3_T * 0.08205 * T * LWC) /
           (Kn1_T * Hhno3_T * 0.08205 * T * LWC +
            Hhno3_T * 0.08205 * T * LWC * HPLUS + HPLUS)^2
end

"""    kHCl(P, T, LWC, HPLUS, Cl) -> [Cl⁻] [M] — SCF:2582-2626 verbatim
(xnw 10/17/17: HCl in the cloud-pH calculation)."""
function kHCl(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, Cl::Float64)
    HCl_T = Hcl * exp(Dhcl * ((1.0 / T) - (1.0 / 298.0)))
    Kcl_T = Kcl * exp(DhrKcl * ((1.0 / T) - (1.0 / 298.0)))
    Hcleff = HCl_T * (1.0 + (Kcl_T / HPLUS))
    xCl = 1.0 / (1.0 + (Hcleff * 0.08205 * T * LWC))
    pHCl = Cl * P * xCl
    return HCl_T * Kcl_T * pHCl / HPLUS           # SCF:2624
end

"""    dkHCl(P, T, LWC, HPLUS, Cl) -> d[Cl⁻]/d[H⁺]

SCF:2641-2686 verbatim (X. Wang 04/2019, :2680-2684)."""
function dkHCl(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, Cl::Float64)
    Hcl_T = Hcl * exp(Dhcl * ((1.0 / T) - (1.0 / 298.0)))
    Kcl_T = Kcl * exp(DhrKcl * ((1.0 / T) - (1.0 / 298.0)))
    return -1.0 * Kcl_T * Hcl_T * Cl * P *
           (1.0 + Hcl_T * 0.08205 * T * LWC) /
           (Kcl_T * Hcl_T * 0.08205 * T * LWC +
            Hcl_T * 0.08205 * T * LWC * HPLUS + HPLUS)^2
end

"""    kNH3(P, T, LWC, HPLUS, NH3, Kw) -> [NH4⁺] [M]

SCF:2700-2743 verbatim.  The Kw argument is the CALLER's — GET_HPLUS passes
the temperature-adjusted Kw_T (SCF:1750, :1779), NOT the base Kw used in
f's own ±Kw/nHPLUS term (the ★ split; the argument deliberately shadows
the module's base-Kw constant, exactly as the Fortran dummy shadows
nothing but receives a different actual)."""
function kNH3(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64,
              NH3::Float64, Kw::Float64)
    Hnh3_T = Hnh3 * exp(Dhnh3 * ((1.0 / T) - (1.0 / 298.0)))
    Ka1_T = Ka1 * exp(DhrKa1 * ((1.0 / T) - (1.0 / 298.0)))
    Hnh3eff = Hnh3_T * (1.0 + ((Ka1_T * HPLUS) / Kw))
    xNH3 = 1.0 / (1.0 + (Hnh3eff * 0.08205 * T * LWC))
    pNH3 = NH3 * P * xNH3
    return HPLUS * Hnh3_T * Ka1_T * pNH3 / Kw     # SCF:2741
end

"""    dkNH3(P, T, LWC, HPLUS, NH3, Kw) -> d[NH4⁺]/d[H⁺]

SCF:2758-2814 verbatim (the 2019 closed-form derivative, :2809-2812); the
Kw argument is the caller's Kw_T (SCF:1799)."""
function dkNH3(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64,
               NH3::Float64, Kw::Float64)
    Hnh3_T = Hnh3 * exp(Dhnh3 * ((1.0 / T) - (1.0 / 298.0)))
    Ka1_T = Ka1 * exp(DhrKa1 * ((1.0 / T) - (1.0 / 298.0)))
    return Ka1_T * Hnh3_T * NH3 * Kw * P *
           (1.0 + Hnh3_T * 0.08205 * T * LWC) /
           (Hnh3_T * 0.08205 * T * LWC * (Kw + Ka1_T * HPLUS) + Kw)^2
end

"""    kFA(P, T, LWC, HPLUS, FA) -> [HCOO⁻] [M] — SCF:2829-2891 verbatim
(J. Moch 12/3/18, V. Shah 05/2020 constants)."""
function kFA(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, FA::Float64)
    HFA_T = Hfa * exp(Dhfa * ((1.0 / T) - (1.0 / 298.0)))
    Kfa_T = Kformate * exp(DhrKfa * ((1.0 / T) - (1.0 / 298.0)))
    Hfaeff = HFA_T * (1.0 + (Kfa_T / HPLUS))
    xFA = 1.0 / (1.0 + (Hfaeff * 0.08205 * T * LWC))
    pFA = FA * P * xFA
    return HFA_T * Kfa_T * pFA / HPLUS            # SCF:2889
end

"""    dkFA(P, T, LWC, HPLUS, FA) -> d[HCOO⁻]/d[H⁺]

SCF:2905-2966 verbatim (the closed-form derivative, :2960-2964)."""
function dkFA(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, FA::Float64)
    HFA_T = Hfa * exp(Dhfa * ((1.0 / T) - (1.0 / 298.0)))
    Kfa_T = Kformate * exp(DhrKfa * ((1.0 / T) - (1.0 / 298.0)))
    return -1.0 * Kfa_T * HFA_T * FA * P *
           (1.0 + HFA_T * 0.08205 * T * LWC) /
           (Kfa_T * HFA_T * 0.08205 * T * LWC +
            HFA_T * 0.08205 * T * LWC * HPLUS + HPLUS)^2
end

"""    kAA(P, T, LWC, HPLUS, AA) -> [CH3COO⁻] [M] — SCF:2980-3040 verbatim
(J. Moch 12/3/18, V. Shah 05/2020 constants)."""
function kAA(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, AA::Float64)
    HAA_T = Haa * exp(Dhaa * ((1.0 / T) - (1.0 / 298.0)))
    Kaa_T = Kacetate * exp(DhrKaa * ((1.0 / T) - (1.0 / 298.0)))
    Haaeff = HAA_T * (1.0 + (Kaa_T / HPLUS))
    xAA = 1.0 / (1.0 + (Haaeff * 0.08205 * T * LWC))
    pAA = AA * P * xAA
    return HAA_T * Kaa_T * pAA / HPLUS            # SCF:3038
end

"""    dkAA(P, T, LWC, HPLUS, AA) -> d[CH3COO⁻]/d[H⁺]

SCF:3054-3114 verbatim (the closed-form derivative, :3107-3111)."""
function dkAA(P::Float64, T::Float64, LWC::Float64, HPLUS::Float64, AA::Float64)
    HAA_T = Haa * exp(Dhaa * ((1.0 / T) - (1.0 / 298.0)))
    Kaa_T = Kacetate * exp(DhrKaa * ((1.0 / T) - (1.0 / 298.0)))
    return -1.0 * Kaa_T * HAA_T * AA * P *
           (1.0 + HAA_T * 0.08205 * T * LWC) /
           (Kaa_T * HAA_T * 0.08205 * T * LWC +
            HAA_T * 0.08205 * T * LWC * HPLUS + HPLUS)^2
end

"""    CaCO3_precip(P, T, HPLUS) -> (fCa, dCa)

[Ca²⁺] in equilibrium with CaCO3(s) and its d/d[H⁺] — SCF:3129-3179
verbatim (V. Shah 12/2019; Ksp = 3.3e-9/DhrKsp −1200 on the same CO2
constant block :3146-3153)."""
function CaCO3_precip(P::Float64, T::Float64, HPLUS::Float64)
    Hco2_T = Hco2 * exp(Dhco2 * ((1.0 / T) - (1.0 / 298.0)))
    Kc1_T = Kc1 * exp(DhrKc1 * ((1.0 / T) - (1.0 / 298.0)))
    Kc2_T = Kc2 * exp(DhrKc2 * ((1.0 / T) - (1.0 / 298.0)))
    Ksp_T = Ksp * exp(DhrKsp * ((1.0 / T) - (1.0 / 298.0)))
    fCa = Ksp_T * HPLUS * HPLUS / (Kc1_T * Kc2_T * Hco2_T * CO2_VV * P)  # :3175
    dCa = 2.0 * Ksp_T * HPLUS / (Kc1_T * Kc2_T * Hco2_T * CO2_VV * P)    # :3177
    return (fCa, dCa)
end

"""    get_hplus(P_atm, T, LWC, ions; SO2 = 0.0, iHPLUS = HPLUS_45) -> Float64

Segment ④ of the SET_SO2 chain — GET_HPLUS, SCF:1658-1876 verbatim: Newton
solve of the cloud-water electroneutrality equation for h = [H⁺] [mol/L]
over the ten ion-balance inputs of segment ② (`ions`, the NamedTuple from
`statechain_ions` — its DUST field is not read here, the metals segment
consumes it).

Keyword `SO2` is SO2_AfterSS [v/v] (SCF:1026: `Spc(id_SO2)·CNVFAC` — the
seasalt-alkalinity update of the same name collapses to a plain v/v read
in 14.8.0); the assembly (Task 4) supplies it, and the default 0.0 is the
no-SO2 state's own value.  `iHPLUS` is the initial guess — the sole Fortran
call site always passes HPLUS_45 = 3.16227766016837953e-5 (pH 4.5, SCF:931,
:1253-1254), the default here.

Newton semantics transcribed exactly (resist cleaning up): init
`ipH = -log10(iHPLUS)`; `MINVAL = 0.01` on |ipH − newpH|; the count==1
no-op `ipH = ipH` (:1760-1761); f/df from the k/dk family above with the
★ Kw / Kw_T SPLIT — f's own ±Kw/nHPLUS term uses the BASE Kw (:1816/:1821,
:1830/:1834) while kNH3/dkNH3 receive `Kw_T = Kw·exp(DhrKw·(1/T − 1/298))`
(:1750, :1779/:1799); two CaCO3 branches selected by `fCa >= TDCA`
(:1811 — all Ca dissolved vs the precipitated `− 2·fCa` term); Newton
update `nnHPLUS = nHPLUS − f/df` then clamp h ∈ [1e-14, 1e-1] (pH ∈ [1,14],
:1843/:1846); `count > 50` → average of the last two pH and exit (:1850-
1860); final `HPLUS = 10^(−newpH)` (:1874).  A NaN newpH aborts (the
Fortran's IT_IS_NAN → GEOS_CHEM_STOP, :1853-1858/:1864-1868)."""
function get_hplus(P_atm::Float64, T::Float64, LWC::Float64, ions;
                   SO2::Float64 = 0.0, iHPLUS::Float64 = HPLUS_45)
    SO4nss, HMSc, TNH3 = ions.SO4nss, ions.HMSc, ions.TNH3
    TNO3, CL, TNA = ions.TNO3, ions.CL, ions.TNA
    TDCA, TFA, TAA = ions.TDCA, ions.TFA, ions.TAA
    # initial pH guess — SCF:1743
    ipH = -log10(iHPLUS)
    # non-volatile aerosol [M] — SCF:1747 (dead: both CaCO3 branches
    # recompute D before use; transcribed for line correspondence)
    D = (2.0 * SO4nss) - TNA - (2.0 * TDCA) + (1.0 * HMSc)
    # temperature-dependent water equilibrium constant — SCF:1750
    Kw_T = Kw * exp(DhrKw * ((1.0 / T) - (1.0 / 298.0)))
    newpH = 0.0                                   # SCF:1753
    count = 0                                     # SCF:1754
    while abs(ipH - newpH) > MINVAL_PH            # SCF:1756
        count += 1
        if count == 1
            ipH = ipH                             # SCF:1760-1761 (verbatim no-op)
        else
            ipH = newpH
        end
        nHPLUS = 10.0^(-ipH)                      # SCF:1766
        # f(x) terms — SCF:1769-1786
        fHCO3 = kCO21(P_atm, T, LWC, nHPLUS)
        fCO3 = kCO22(P_atm, T, LWC, nHPLUS)
        fHSO3 = kSO21(P_atm, T, LWC, nHPLUS, SO2)
        fSO3 = kSO22(P_atm, T, LWC, nHPLUS, SO2)
        fHNO3 = kHNO3(P_atm, T, LWC, nHPLUS, TNO3)
        fNH4 = kNH3(P_atm, T, LWC, nHPLUS, TNH3, Kw_T)   # ★ Kw_T — SCF:1779
        fHCl = kHCl(P_atm, T, LWC, nHPLUS, CL)
        fFA = kFA(P_atm, T, LWC, nHPLUS, TFA)
        fAA = kAA(P_atm, T, LWC, nHPLUS, TAA)
        # f'(x) terms — SCF:1789-1805
        dHCO3 = dkCO21(P_atm, T, LWC, nHPLUS)
        dCO3 = dkCO22(P_atm, T, LWC, nHPLUS)
        dHSO3 = dkSO21(P_atm, T, LWC, nHPLUS, SO2)
        dSO3 = dkSO22(P_atm, T, LWC, nHPLUS, SO2)
        dHNO3 = dkHNO3(P_atm, T, LWC, nHPLUS, TNO3)
        dNH4 = dkNH3(P_atm, T, LWC, nHPLUS, TNH3, Kw_T)  # ★ Kw_T — SCF:1799
        dHCl = dkHCl(P_atm, T, LWC, nHPLUS, CL)
        dFA = dkFA(P_atm, T, LWC, nHPLUS, TFA)
        dAA = dkAA(P_atm, T, LWC, nHPLUS, TAA)
        # [Ca²⁺] in equilibrium with CaCO3(s) — SCF:1807
        fCa, dCa = CaCO3_precip(P_atm, T, nHPLUS)
        if fCa >= TDCA                            # SCF:1811 — all Ca dissolved
            D = (2.0 * SO4nss) - (TNA + 2.0 * TDCA)
            f = D - nHPLUS + Kw / nHPLUS + fHCO3 + 2.0 * fCO3 + fHSO3 +
                2.0 * fSO3 + fHNO3 - fNH4 + fHCl + fFA + fAA
            df = -1.0 - Kw / nHPLUS / nHPLUS + dHCO3 + 2.0 * dCO3 + dHSO3 +
                 2.0 * dSO3 + dHNO3 - dNH4 + dHCl + dFA + dAA
        else                                      # SCF:1825 — precipitated
            D = (2.0 * SO4nss) - TNA
            f = D - nHPLUS + Kw / nHPLUS + fHCO3 + 2.0 * fCO3 + fHSO3 +
                2.0 * fSO3 + fHNO3 - fNH4 + fHCl + fFA + fAA - 2.0 * fCa
            df = -1.0 - Kw / nHPLUS / nHPLUS + dHCO3 + 2.0 * dCO3 + dHSO3 +
                 2.0 * dSO3 + dHNO3 - dNH4 + dHCl + dFA + dAA - 2.0 * dCa
        end
        # Newton update — SCF:1840, clamp to pH ∈ [1,14] — :1843/:1846
        nnHPLUS = nHPLUS - f / df
        nnHPLUS = max(nnHPLUS, 1.0e-14)
        nnHPLUS = min(nnHPLUS, 1.0e-1)
        if count > 50                             # SCF:1850 — average last 2 pH
            newpH = ((-log10(nnHPLUS)) + (-log10(nHPLUS))) / 2.0
            isnan(newpH) && error("get_hplus: newpH NaN (nnHPLUS=$nnHPLUS, ",
                                  "nHPLUS=$nHPLUS)")   # GEOS_CHEM_STOP :1853-1858
            break
        else
            newpH = -log10(nnHPLUS)
            isnan(newpH) && error("get_hplus: newpH NaN (nnHPLUS=$nnHPLUS)")  # :1864-1868
        end
    end
    return 10.0^(-newpH)                          # SCF:1874
end
