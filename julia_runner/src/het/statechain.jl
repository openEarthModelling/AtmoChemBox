
# ═════════════════════════════════════════════════════════════════════════════
# The SET_SO2 state-derivation chain — segment ① (met: LWC/AIRDEN/P_atm),
# segment ② (the ten ion-balance inputs), segment ③ (transition metals) and
# segment ④ (GET_HPLUS, the cloud-water pH Newton solve).  Gap 3 Tasks 2-3
# (2026-11-03); SCF = origin_mechanisms/geoschem_14.8.0/fullchem/
# fullchem_SulfurChemFuncs.F90 (the real-Fortran reference box drives these
# same lines per tick — see docs/kpp_box_phase2_het_derivation_chain.md §3).
# Task 4 adds the composition capstone `statechain(sc, c)` — the one symbol
# exported from this shard.  Segment ⑤ (`statechain_halides`, 2026-11-03,
# the pinned-state dump's fix) adds the halide/sea-salt family and segment
# ⑤b (`statechain_cld`) the cloud family (geometry + in-cloud halides +
# the pHCloud pH-value semantics) from fullchem_HetStateFuncs.F90 — see
# their docstrings.
# ═════════════════════════════════════════════════════════════════════════════

"""AIRDEN [kg air/m³] on the scenario's NUMDEN — the glue isomorphism
(kpp_reference_box/gas_box/kpp_box_host_glue.F90:303-310): the box's
State_Met%AIRDEN is derived from the SAME numden the chemistry runs on
(airden = numden·1e3·AIRMW/AVO), which is what makes SCF:1024's
CNVFAC = 1e3·AIRMW/(AIRDEN·AVO) collapse to C/NUMDEN (to fp rounding).
The Julia seam has no State_Met — NUMDEN is the air-density carrier."""
_airden(sc::HetScenario) = sc.NUMDEN * 1.0e3 * AIRMW_GEOS / AVO

"""    statechain_met(sc) -> (LWC, AIRDEN, P_atm)

Segment ① of the SET_SO2 state-derivation chain — the meteorological
inputs SCF computes at entry (the Julia seam derives each from HetScenario
fields instead of State_Met):

  AIRDEN  SCF:1023 RHO = State_Met%AIRDEN — via the glue isomorphism on
          NUMDEN (`_airden`)
  P_atm   SCF:1040 PATM = PMID_DRY[hPa]/(ATM·1e-2), ATM = 101325 Pa; the
          box's PMID_DRY is ideal gas on the same AIRDEN (glue :327-328:
          AIRDEN·RSTARG·T·10/AIRMW [hPa])
  LWC     SCF:1053-1072, the DEFAULT wetdep branch (the box defines no
          QQ3D — no LUO_WETDEP): grid LWC = QL·AIRDEN·1e-3
          [m³ H₂O/m³ air], forced ≥ 0 (QL can be negative, :1064), then
          SafeDiv by FC for the IN-CLOUD value (:1072 — sulfate chemistry
          runs at in-cloud LWC; products re-multiply FC downstream).

Pure derivation — no gate.  The SET_SO2 entry gate (SCF:1078-1085) is the
assembly's concern (later task), as in the Fortran, which computes ② only
inside it."""
function statechain_met(sc::HetScenario)
    airden = _airden(sc)
    # SCF:1040 + glue :327-328: PATM [atm] = (AIRDEN·RSTARG·T·10/AIRMW)/(ATM·1e-2)
    P_atm = airden * RSTARG * sc.T * 10.0 / AIRMW_GEOS / 1013.25
    # SCF:1053-1072 (default branch :1056/:1060): QL[kg/kg]·AIRDEN[kg/m³]·1e-3,
    # max(0,·) :1064, SafeDiv(LWC, FC, 0) :1072 — Fortran-exact _safe_div
    LWC = _safe_div(max(0.0, sc.QL * airden * 1.0e-3), sc.CldFr, 0.0)
    return (LWC = LWC, AIRDEN = airden, P_atm = P_atm)
end

# DSTbin1's MW_g [g/mol] — species_database.yml, all seven bins share it
# (SCF:1227 "Get the MW in g from DSTbin1 (all dust bins have the same MW)";
# the phase-2 box loads the real database via qfyaml)
const MW_DST_G = 29.0

"""    statechain_ions(sc, c, LWC) -> (SO4nss, HMSc, TNH3, CL, TNA, DUST,
                                      TDCA, TNO3, TFA, TAA)

Segment ② of the SET_SO2 chain — the ten ion-balance inputs GET_HPLUS
consumes (SCF:1169-1254), each a verbatim transcription with its units
exactly as SCF uses it: SO4nss/HMSc/TNA/TDCA [mol/L], TNH3/CL/TNO3/TFA/
TAA [v/v], DUST [ng/m³].  Species reads go through
`_conc = merge(sc.chain_conc, c)` (state wins, absent key reads 0 — the
chain-only species DSTbin1-7/NH3/NH4/SALA/SALC arrive via chain_conc),
EXCEPT SALACL/SALCCL, which come from `sc.educt_conc`: the Julia box
prescribes those reservoirs (option B — external to the gas ODE), where
the Fortran reads Spc(id_SALACL/SALCCL) state; HCl stays a state read.

CNVFAC = 1e3·AIRMW/(AIRDEN·AVO) (SCF:1024) on the glue-derived AIRDEN.
HMSc's Fortran guard `IS_FULLCHEM .and. id_HMS > 0` (:1177) is always true
in the fullchem box (glue :154, HMS registered).  Precondition: LWC > 1e-20
— the Fortran computes ② only inside the SET_SO2 entry gate (:1078-1085);
the LWC-divisions are NOT guarded here (call through the gate, later task)."""
function statechain_ions(sc::HetScenario, c, LWC::Float64)
    _conc = merge(sc.chain_conc, c)     # state wins; absent key reads 0
    cnvfac = 1.0e3 * AIRMW_GEOS / (_airden(sc) * AVO)   # SCF:1024
    g(nm) = get(_conc, nm, 0.0)
    # non-sea-salt sulfate, cloud scavenging 0.7 — SCF:1169-1170 [mol/L]
    SO4nss = 1.0e3 * (0.7 * g("SO4") + g("SO4s")) / (LWC * AVO)
    # HMS treated nonvolatile like sulfate, 0.7 — SCF:1178 [mol/L]
    HMSc = 1.0e3 * g("HMS") * 0.7 / (LWC * AVO)
    # total ammonia (0.7·NH4 + NH3) — SCF:1183-1184 [v/v]
    TNH3 = (0.7 * g("NH4") + g("NH3")) * cnvfac
    # total chloride: 0.7·SALACL + SALCCL from educt_conc + state HCl —
    # SCF:1188-1190 [v/v]
    CL = ((0.7 * get(sc.educt_conc, "SALACL", 0.0) +
           get(sc.educt_conc, "SALCCL", 0.0)) + g("HCl")) * cnvfac
    # formic / acetic acid, gaseous (no scavenging) — SCF:1195 / :1200 [v/v]
    TFA = g("HCOOH") * cnvfac
    TAA = g("ACTA") * cnvfac
    # sea-salt NVC as Na+ equivalents, 0.7 fine-mode scavenging and the
    # upstream 31.6·0.359/23 conversion — SCF:1207-1210 [mol/L]
    TNA = 1.0e3 * (0.7 * g("SALA") + g("SALC")) *
          (31.6 * 0.359 / 23.0) / (LWC * AVO)
    # seven dust bins -> ng/m3 (MW_g from DSTbin1) — SCF:1228-1237
    DUST = (g("DSTbin1") + g("DSTbin2") + g("DSTbin3") + g("DSTbin4") +
            g("DSTbin5") + g("DSTbin6") + g("DSTbin7")) *
           1.0e15 * MW_DST_G / AVO
    # divalent dust cations: 0.071/40.08 + 0.011/24.31 = 2.22e-3 (3 % soluble
    # Ca + 0.6 % soluble Mg, Engelbrecht et al. 2016; 1e-12 = m3->L & ng->g)
    # — SCF:1239-1243 [mol/L]
    TDCA = DUST * 2.22e-15 / LWC
    # total nitrate (HNO3 + 0.7·NIT + NITs) — SCF:1247-1249 [v/v]
    TNO3 = (g("HNO3") + 0.7 * g("NIT") + g("NITs")) * cnvfac
    return (SO4nss = SO4nss, HMSc = HMSc, TNH3 = TNH3, CL = CL, TNA = TNA,
            DUST = DUST, TDCA = TDCA, TNO3 = TNO3, TFA = TFA, TAA = TAA)
end

# pFe's MW_g [g/mol] — species_database.yml (anthropogenic iron); the SCF
# metals block reads SpcData(id_pFe)%Info%MW_g (:1289, :1320, :1323)
const MW_PFE_G = 55.85

"""    statechain_metals(sc, DUST) -> (MnII = …, FeIII = …)

Segment ③ of the SET_SO2 chain — the transition-metal concentrations
AQCHEM_SO2 consumes [mol/L], SCF:1264-1345 verbatim.  The Fortran wraps the
block in `IF (Input_Opt%LMETALCATSO2)` — always on in the box (the
GEOS-Chem default; the Julia seam has no Input_Opt), transcribed ungated.

DUST [ng/m³] is segment ②'s field (statechain_ions); pFe is a chain-only
tracer (ruling B — DST1-7/NH3/NH4/SALA/SALC/pFe), read from
`sc.chain_conc` (absent → 0, the Fortran `ELSE Fe_ant = 0` branch :1293-
1295; the id_pFe > 0 test is the always-registered fullchem case).  The
SET_SO2-local in-cloud LWC and CNVFAC are re-derived through segment ①
(the metals divisions use the same local LWC the ion inputs divide by).
The box glue fixes AD = AIRDEN and AIRVOL = 1 m³ (kpp_box_host_glue.F90:
329-331 — "entries use only AD/AIRVOL"), so SCF:1287-1290's `AD/AIRVOL`
collapses to AIRDEN.

Transcription quirks kept verbatim: Mn_ant divides by 10 while the comment
says 1/30 (:1297-1299 — the CODE wins), Fe_d_nat divides by pFe's MW_g
(:1322-1324 — not natural iron's 55.85 by name, though the value coincides),
and Fe_tot (:1303) is computed but never used downstream."""
function statechain_metals(sc::HetScenario, DUST::Float64)
    FeIII = 0.0                                  # SCF:1264-1265
    MnII = 0.0
    met = statechain_met(sc)                     # segment ①: SET_SO2-local LWC
    LWC = met.LWC
    cnvfac = 1.0e3 * AIRMW_GEOS / (met.AIRDEN * AVO)   # SCF:1024
    # natural Fe/Mn [ng/m³] — SCF:1281 (3.5 % of dust mass, Taylor &
    # McLennan 1985), :1283 (Mn = Fe/50, Desbouefs et al. 2005)
    Fe_nat = DUST * 35.0e-3
    Mn_nat = Fe_nat / 50.0
    # anthropogenic Fe [molec/cm³ → ng/m³] — SCF:1287-1290 (AD/AIRVOL =
    # AIRDEN in the 1 m³ box)
    Fe_ant = get(sc.chain_conc, "pFe", 0.0) * cnvfac * 1.0e12 * met.AIRDEN /
             (AIRMW_GEOS / MW_PFE_G)
    # anthropogenic Mn [ng/m³] — SCF:1299 (code /10; comment claims 1/30)
    Mn_ant = Fe_ant / 10.0
    Mn_tot = Mn_ant + Mn_nat                     # SCF:1302
    Fe_tot = Fe_ant + Fe_nat                     # SCF:1303 (unused downstream)
    # Mn [ng/m³ → mol/L]: 50 % dissolved (Spokes et al. 1994), MW 54.94 —
    # SCF:1309-1315 (1e-9 g/ng, 1e-3 m³/L)
    if LWC > 0.0
        Mn_d = Mn_tot * 1.0e-9 / 54.94 / LWC * 1.0e-3
        Mn_d = Mn_d * 0.5
    else
        Mn_d = 0.0
    end
    # Fe: 10 % anthropogenic / 1 % dust solubility, both via pFe's MW_g —
    # SCF:1318-1329
    if LWC > 0.0
        Fe_d_ant = Fe_ant * 1.0e-9 / MW_PFE_G / LWC * 1.0e-3
        Fe_d_nat = Fe_nat * 1.0e-9 / MW_PFE_G / LWC * 1.0e-3
        Fe_d = Fe_d_ant * 0.1 + Fe_d_nat * 0.01
    else
        Fe_d = 0.0
    end
    # sunlight speciation — SCF:1332-1340 (day 10 % / night 90 % Fe(III))
    if sc.SUNCOS > 0.0
        FeIII = Fe_d * 0.1
    else
        FeIII = Fe_d * 0.9
    end
    MnII = Mn_d                                  # SCF:1344 (Mn(II) always)
    return (MnII = MnII, FeIII = FeIII)
end

# ═════════════════════════════════════════════════════════════════════════════
# GET_HPLUS's OWN equilibrium constants — SCF:2194-2199 (SO2), :1909-1916
# (CO2), :2470-2473 (HNO3), :2719-2722 (NH3), :2601-2604 (HCl), :2864-2867
# (HCOOH), :3014-3017 (CH3COOH), :3146-3155 (CaCO3), :1721-1723 (water).
# SCF repeats one PARAMETER block per function; Julia defines each family
# once.  Temperature form throughout: exp(D·(1/T − 1/298)) — Tref 298.
#
# ★ TWO CONSTANT SETS, NEVER UNIFIED: these are deliberately DIFFERENT from
# the AQCHEM_SO2 set already in kcld.jl (`_kcl_chain`: Ks2 = 6.31e-8 with
# B 5.05, HCSO2 = 1.22 with 10.55, Tref 298.15, the (298.15/T − 1) form).
# The Fortran itself carries two sets — GET_HPLUS vs AQCHEM_SO2 — and the
# Julia seam mirrors that split: do NOT share, alias, or deduplicate these
# with kcld.jl's locals.  Unifying them would silently shift the pH root and
# break Task 4's 1e-5 gate through K_CLD(5) ∝ 1/h.  (kcld.jl's same-named
# Ks1/Ks2/HCSO2 are function-LOCAL and keep shadowing these — its behavior
# is untouched.)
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
const Ks2      = 6.6e-8          # ★ ≠ kcld.jl's 6.31e-8 (AQCHEM set)
const Hso2     = 1.23            # ★ ≠ kcld.jl's HCSO2 = 1.22
const Dhso2    = 3.14e3          # ★ ≠ kcld.jl's 10.55 (298.15-form B)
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
kcld.jl's AQCHEM_SO2 set (see the constants block above)."""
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

# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑤ — the halide / sea-salt derivation chain ("gap3 for halides",
# 2026-11-03).  HSF = fullchem_HetStateFuncs.F90 (14.8.0).  Both source
# subroutines run UNCONDITIONALLY in SetStateHet (Get_Theta_Ice HSF:800,
# Halide_Conc HSF:803), OUTSIDE the SET_SO2 gate — the capstone therefore
# applies this segment in BOTH branches.  Driver order (kpp_box_driver.F90
# :71-73): the sulfur rates (SET_SO2) run BEFORE SetStateHet, so a gate-on
# tick's pHCloud write (SCF:1259, -log10(HPLUS)) is what SetStateHet's
# H_conc_LCl = 10^(-pHCloud) (HSF:213) reads — same tick, no lag.
# ═════════════════════════════════════════════════════════════════════════════

"""    _ssa_conc(n_x, surf_area, r_w) -> conc_x [mol/L]

Get_Halide_SsaConc verbatim (HSF:1155-1199): V_tot = (surf_area·r_w/3)·1e-3
[L(liq)/cm³(air)], the V_tot ≤ 1e-20 out-of-cloud skip → 0, then
conc_x = max((n_x/AVO)/V_tot, 0)."""
function _ssa_conc(n_x::Float64, surf_area::Float64, r_w::Float64)
    V_tot = (surf_area * r_w / 3.0) * 1.0e-3             # HSF:1187
    V_tot <= 1.0e-20 && return 0.0                       # HSF:1191
    return max((n_x / AVO) / V_tot, 0.0)                 # HSF:1197
end

"""    statechain_halides(sc, c) -> NamedTuple

Segment ⑤ of the derivation chain — the sea-salt halide composition family
the pinned-state per-row dump (2026-11-03) proved is 100 % of the KPP-vs-
Julia het divergence: the kernels are exact, Julia froze this family's
scenario literals at t=0.  Transcribed verbatim from HSF (SetStateHet's
unconditional blocks):

  f_Alk / gates  HSF:216-231 — f_Alk = clamp(SafeDiv(SALxAL, SALx), 0, 1),
                 is_Alk = |f_Alk| > 0.01, f_Acid = 1 − f_Alk.  ★ The
                 denominators SALA/SALC are chain-only DB species the box
                 glue never fills (ruling B) → Species%Conc ≡ 0 → SafeDiv
                 alt → f_Alk = 0 → BOTH families ACID from t=0 — the box
                 artifact the dump pinned (SSC_is_Acid K=1 vs J=0 was the
                 70×/24× hour-1 suppression on the BrSALC rows).
  AteAeropH      HSF:209-212 — pHSSA(:) = State_Chm%AteAeropH, never filled
                 by the box glue → 0: H_conc_SSA = 10⁰ = 1 mol/L and
                 Gam_ClNO2's H⁺ slot receives 0 (Cl path open, the pH ≥ 2
                 cutoff never trips).  Same artifact class as KaqHMS's
                 pH_a = 0 (§6.5 ruling (a)).  H_conc_SSC is hardcoded
                 10⁻⁵ (HSF:216).
  halide concs   HSF:996-1017 — Get_Halide_SsaConc on the ACL surface for
                 the fine bin (Br-/Cl- from BrSALA/SALACL), surface bin 12
                 for coarse (BrSALC/SALCCL) — the same `_surface` accessors
                 the uptake kernels use.
  Br/Cl ratios   HSF:1030-1038 — only when the Cl conc > 0; the entry
                 zeroing (HSF:930-944) makes the else-branch 0, not
                 previous-tick.
  frac_SALACL    HSF:1047-1053 — SALACL / (SALACL + NIT + SO4), 0 on zero
                 denominator.
  thetas         Get_Theta_Ice (HSF:842-884, called with state gases
                 HSF:800) — Langmuir competitive adsorption for HNO3/HCl,
                 the 4.14e-10·HBr^0.88 power law (capped at 1).

NOT ported here: the Get_Halide_CldConc cloud family (Br/Cl_conc_Cld,
frac_*_Cld*, Br_over_Cl_Cld, the derived cloud geometry) — that is
segment ⑤b (`statechain_cld`) — and the HSO3/SO3 cloud speciation reads
(deferred: the HOBr rows closed to 0.89-1.07 without them).  The ⑤-era
phCloud semantic seam (Fortran passes the pH VALUE into Gam_ClNO2's H⁺
slot; Julia's field was H⁺-semantic) is CLOSED by ⑤b: `phCloud` now
carries the pH value everywhere (see common.jl).

Species reads go through merge(educt_conc, chain_conc, c) — state wins;
the six prescribed reservoirs (SALACL/SALCCL/SALAAL/SALCAL/BrSALA/BrSALC)
fall back to `educt_conc` (live in the deplete closure, prescribed in
state mode), the chain-only species to `chain_conc`, everything else to 0.
`H_conc_lCl` is NOT set here — it is 10^(-pHCloud) (HSF:213) on THIS
tick's pHCloud, so the capstone sets it in BOTH branches (gate-on on the
fresh −log10(h), gate-off 10⁰ = 1.0 on the entry-zeroed member)."""
function statechain_halides(sc::HetScenario, c)
    hal = merge(sc.educt_conc, sc.chain_conc, c)   # state wins
    g(nm) = get(hal, nm, 0.0)

    # — f_Alk / acid-alkaline gates (HSF:216-231) ————————————————
    f_Alk_SSA = clamp(_safe_div(g("SALAAL"), g("SALA"), 0.0), 0.0, 1.0)
    f_Alk_SSC = clamp(_safe_div(g("SALCAL"), g("SALC"), 0.0), 0.0, 1.0)
    SSA_is_Alk = abs(f_Alk_SSA) > 0.01
    SSC_is_Alk = abs(f_Alk_SSC) > 0.01

    # — the AteAeropH artifact family (HSF:209-216) —————————————
    phSSA = 0.0                     # State_Chm%AteAeropH, never filled
    H_conc_SSA = 10.0^(-phSSA)      # = 1 mol/L — the box artifact
    H_conc_SSC = 1.0e-5             # hardcoded 10^-5 (HSF:216)

    # — halide concs in sea salt (HSF:996-1017) ————————————————————
    aclA, aclR = _surface(sc, ACL_IDX)              # fine bin (ACL)
    sscA, sscR = _surface(sc, 12)                   # coarse bin
    Br_conc_SSA = _ssa_conc(g("BrSALA"), aclA, aclR)
    Br_conc_SSC = _ssa_conc(g("BrSALC"), sscA, sscR)
    Cl_conc_SSA = _ssa_conc(g("SALACL"), aclA, aclR)
    Cl_conc_SSC = _ssa_conc(g("SALCCL"), sscA, sscR)

    # — Br⁻/Cl⁻ ratios (HSF:1030-1038, entry-zeroed :930-944) ————
    Br_over_Cl_SSA = Cl_conc_SSA > 0.0 ? Br_conc_SSA / Cl_conc_SSA : 0.0
    Br_over_Cl_SSC = Cl_conc_SSC > 0.0 ? Br_conc_SSC / Cl_conc_SSC : 0.0

    # — SALACL share of the fine-bin ClNO3 channel (HSF:1047-1053) —
    fs_den = g("SALACL") + g("NIT") + g("SO4")
    frac_SALACL = fs_den > 0.0 ? g("SALACL") / fs_den : 0.0

    # — ice-surface coverages (Get_Theta_Ice HSF:842-884) —————————
    KLangC1 = (7.5e-5 * exp(4585.0 / sc.T)) / 2.7e14
    KLangC2 = (1.3e-5 * exp(4600.0 / sc.T)) / 3.0e14
    th_den = 1.0 + KLangC1 * g("HNO3") + KLangC2 * g("HCl")
    HNO3_theta = KLangC1 * g("HNO3") / th_den
    HCl_theta = KLangC2 * g("HCl") / th_den
    HBr_theta = min(4.14e-10 * g("HBr")^0.88, 1.0)

    return (f_Alk_SSA = f_Alk_SSA, f_Alk_SSC = f_Alk_SSC,
            f_Acid_SSA = 1.0 - f_Alk_SSA, f_Acid_SSC = 1.0 - f_Alk_SSC,
            SSA_is_Alk = SSA_is_Alk, SSC_is_Alk = SSC_is_Alk,
            SSA_is_Acid = !SSA_is_Alk, SSC_is_Acid = !SSC_is_Alk,
            phSSA1 = phSSA, phSSA2 = phSSA,
            H_conc_SSA = H_conc_SSA, H_conc_SSC = H_conc_SSC,
            Br_conc_SSA = Br_conc_SSA, Br_conc_SSC = Br_conc_SSC,
            Cl_conc_SSA = Cl_conc_SSA, Cl_conc_SSC = Cl_conc_SSC,
            Br_over_Cl_SSA = Br_over_Cl_SSA, Br_over_Cl_SSC = Br_over_Cl_SSC,
            frac_SALACL = frac_SALACL,
            HNO3_theta = HNO3_theta, HCl_theta = HCl_theta,
            HBr_theta = HBr_theta)
end

# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑤b — the CLOUD halide family (Cld_Params + Henry + Get_Halide_
# CldConc + the Br/Cl split, 2026-11-03).  The residual half of the pinned-
# state dump's fix: after ⑤ the O3uptkByBrSAL* rows still ran 0.4-0.6× and
# ClNO2uptkByBrS* 0.15-0.2× — all three consume the cloud composition
# members this segment derives.  Call order in SetStateHet: Cld_Params
# (HSF:790) → Get_Theta_Ice (:800) → Halide_Conc (:803) — all UNCONDITIONAL,
# outside the SET_SO2 gate, so the capstone applies ⑤b in BOTH branches
# with the branch's OWN pHCloud (driver order :71-73: SET_SO2 ran first —
# gate-on ticks read the fresh −log10(HPLUS) write, gate-off ticks the
# SCF:1006-1007 entry zeroing pHCloud = 0).
# ═════════════════════════════════════════════════════════════════════════════

# henry_mod.F90 module constants (:53-55) — Henry's own set, NOT the
# GET_HPLUS/AQCHEM families above (three constant sets, never unified)
const HENRY_TREF = 298.15             # [K]
const HENRY_R    = 8.3144598          # [J K⁻¹ mol⁻¹]
const HENRY_ATM  = 101.325            # [kPa] (upstream's "[mPa (!)]" is wrong)

"""    _l2g_halide(K0, CR, pKa, TK, H2OLIQ, pH) -> L2G [1]

Compute_L2G_Local (HSF:1214-1276) = CALC_KH (henry_mod.F90:111) → CALC_HEFF
(:199-202) → L2G = HEFF·H2OLIQ, verbatim.  ★ The pH > 0 gate is the
box-relevant one: gate-off ticks carry pHCloud = 0 (the SCF entry zeroing),
and Calc_Heff's `pH > 0` test FAILS → NO dissociation boost (HEFF = KH) —
the halide cloud concs collapse to the plain-Henry value, exactly the
Fortran's gate-off arithmetic."""
function _l2g_halide(K0::Float64, CR::Float64, pKa::Float64, TK::Float64,
                     H2OLIQ::Float64, pH::Float64)
    KH = K0 * exp(CR * (1.0 / TK - 1.0 / HENRY_TREF)) * HENRY_R * TK / HENRY_ATM
    HEFF = KH                                   # Calc_Heff :199
    if pH > 0.0 && pKa > -100.0                 # :200 — the ★ gate
        HEFF = KH * (1.0 + 10.0^(pH - pKa))     # :201
    end
    return HEFF * H2OLIQ                        # HSF:1271
end

"""    statechain_cld(sc, c, pH_cloud) -> NamedTuple

Segment ⑤b — the cloud geometry + in-cloud halide composition family,
transcribed verbatim (validated to 16 digits against the K dump's pin row,
2026-11-03):

  Cld_Params     rateLawUtilFuncs.F90:281-417 — condensate volumes
                 VLiq = QL·AD/DENS_LIQ/vAir, VIce likewise (DENS 1e-3 /
                 0.91e-3 kg/cm³); rLiq marine 1e-3 (the box is 100 % ocean:
                 glue :318-319 FRLAND=0/FROCEAN=1 → the CLDR_MARI branch);
                 rIce Heymsfield-2014 3-branch α/β on T (:400-409), rIce =
                 0.5·α·exp(β·(T−273.15))/1e4; areas ALiq = 3·VLiq/rLiq,
                 aIce = 3·VIce/rIce·2.25 (Schmitt & Heymsfield's 9×
                 cross-section).  vAir = AIRVOL·1e6 = 1e6 cm³ (glue :331,
                 the 1 m³ box); AD = State_Met%AD = the glue-derived AIRDEN
                 (= segment ①'s `_airden`).  No-cloud exit (QL+QI ≤ 0 ∨
                 CLDF ≤ 0, :340-348): rLiq = 6e-4 CONT (the exit branch
                 ignores marine/land), rIce = 38.5e-4, areas 0.
  halide concs   Get_Halide_CldConc (HSF:1070-1141) — V_tot = SafeDiv(VLiq,
                 H%CldFr(clamped), 0) (the VIce/T2L line :1108 is commented
                 out upstream); V_tot < 1e-20 → both concs 0; per halide:
                 L2G → F_L = L2G/(1+L2G) → conc = F_L·total/(V_tot·AVO·1e-3)
                 [mol/L], with Cl⁻ (K0=1.0, CR=9000, pKa=−6.3) and Br⁻
                 (K0=0.75, CR=10200, pKa=−9.0) and totals HBr = C(HBr) +
                 0.7·C(BrSALA) + C(BrSALC) / HCl = C(HCl) + 0.7·C(SALACL) +
                 C(SALCCL) (HSF:949-950).
  the split      HSF:928-942 zero every member at ENTRY (so a failed guard
                 leaves 0, not a previous value), then Br/Cl_conc_CldG/A/C
                 = conc·component/denom only when denom > 0 (:957-971);
                 totals unconditional (:974-975); fracs and Br_over_Cl_Cld
                 guarded on their totals (:978-989, :1034-1035).

`pH_cloud` is THIS tick's pHCloud the Fortran member holds when Halide_Conc
runs (the capstone passes gate-on −log10(h) / gate-off 0.0).  NOT ported:
the HSO3/SO3 cloud speciation reads (SetStateHet :197-201) — the HOBr rows
already closed to 0.89-1.07 without them; deferred."""
function statechain_cld(sc::HetScenario, c, pH_cloud::Float64)
    hal = merge(sc.educt_conc, sc.chain_conc, c)   # state wins (as ⑤)
    g(nm) = get(hal, nm, 0.0)

    # — Cld_Params (rateLawUtilFuncs.F90:281-417) ————————————————————————
    airden = _airden(sc)                    # State_Met%AD (glue :329)
    VLiq = 0.0
    if sc.QL + sc.QICE <= 0.0 || sc.CldFr <= 0.0
        rLiq = 6.0e-4                       # CLDR_CONT (:317, exit branch)
        rIce = 38.5e-4                      # CLDR_ICE (:323)
        aLiq = 0.0
        aIce = 0.0
    else
        rLiq = 1.0e-3                       # CLDR_MARI (:320; marine box)
        VLiq = sc.QL * airden / 1.0e-3 / 1.0e6        # :374 (DENS_LIQ, vAir 1e6)
        VIce = sc.QICE * airden / 0.91e-3 / 1.0e6     # :375 (DENS_ICE)
        aLiq = 3.0 * VLiq / rLiq                       # :376
        if sc.T < 202.0                                # :400-409
            alpha, beta = 83.3, 0.0184
        elseif sc.T < 217.0
            alpha, beta = 9.1744e4, 0.117
        else
            alpha, beta = 308.4, 0.0152
        end
        rIce = 0.5 * alpha * exp(beta * (sc.T - 273.15)) / 1.0e4   # :412
        aIce = 3.0 * VIce / rIce * 2.25                            # :415
    end

    # — Halide_Conc entry zeroing (HSF:928-942) ——————————————————————————
    BrC_CldG = BrC_CldA = BrC_CldC = 0.0
    ClC_CldG = ClC_CldA = ClC_CldC = 0.0
    Br_conc = Cl_conc = 0.0
    # — Get_Halide_CldConc (HSF:1070-1141) ————————————————————————————————
    cldfr = min(max(sc.CldFr, 0.0), 1.0)    # H%CldFr (:175)
    V_tot = _safe_div(VLiq, cldfr, 0.0)     # :1109-1110
    if V_tot >= 1.0e-20                     # :1113 (else concs stay 0)
        HBr_tot = g("HBr") + 0.7 * g("BrSALA") + g("BrSALC")     # :949
        HCl_tot = g("HCl") + 0.7 * g("SALACL") + g("SALCCL")     # :950
        L2G = _l2g_halide(1.0, 9000.0, -6.3, sc.T, V_tot, pH_cloud)  # :1126
        F_L = L2G / (1.0 + L2G)
        Cl_conc = F_L * HCl_tot / (V_tot * AVO * 1.0e-3)            # :1131
        L2G = _l2g_halide(7.5e-1, 10200.0, -9.0, sc.T, V_tot, pH_cloud)  # :1134
        F_L = L2G / (1.0 + L2G)
        Br_conc = F_L * HBr_tot / (V_tot * AVO * 1.0e-3)            # :1139
    end
    # — the split (HSF:957-971; unconditional over the possibly-0 concs) —
    denom = g("HBr") + 0.7 * g("BrSALA") + g("BrSALC")
    if denom > 0.0
        BrC_CldG = Br_conc * g("HBr") / denom
        BrC_CldA = Br_conc * 0.7 * g("BrSALA") / denom
        BrC_CldC = Br_conc * g("BrSALC") / denom
    end
    denom = g("HCl") + 0.7 * g("SALACL") + g("SALCCL")
    if denom > 0.0
        ClC_CldG = Cl_conc * g("HCl") / denom
        ClC_CldA = Cl_conc * 0.7 * g("SALACL") / denom
        ClC_CldC = Cl_conc * g("SALCCL") / denom
    end
    # totals (:974-975) — unconditional
    Br_conc_Cld = BrC_CldA + BrC_CldC + BrC_CldG
    Cl_conc_Cld = ClC_CldA + ClC_CldC + ClC_CldG
    # fracs (:978-989) + Br/Cl (:1034-1035), guarded → entry-zeroed 0
    frac_Br_CldA = frac_Br_CldC = frac_Br_CldG = 0.0
    frac_Cl_CldA = frac_Cl_CldC = frac_Cl_CldG = 0.0
    Br_over_Cl_Cld = 0.0
    if Br_conc_Cld > 0.0
        frac_Br_CldA = BrC_CldA / Br_conc_Cld
        frac_Br_CldC = BrC_CldC / Br_conc_Cld
        frac_Br_CldG = BrC_CldG / Br_conc_Cld
    end
    if Cl_conc_Cld > 0.0
        frac_Cl_CldA = ClC_CldA / Cl_conc_Cld
        frac_Cl_CldC = ClC_CldC / Cl_conc_Cld
        frac_Cl_CldG = ClC_CldG / Cl_conc_Cld
    end
    if Cl_conc_Cld > 0.0
        Br_over_Cl_Cld = Br_conc_Cld / Cl_conc_Cld
    end

    return (aLiq = aLiq, rLiq = rLiq, aIce = aIce, rIce = rIce,
            Br_conc_Cld = Br_conc_Cld, Cl_conc_Cld = Cl_conc_Cld,
            frac_Br_CldA = frac_Br_CldA, frac_Br_CldC = frac_Br_CldC,
            frac_Br_CldG = frac_Br_CldG, frac_Cl_CldA = frac_Cl_CldA,
            frac_Cl_CldC = frac_Cl_CldC, frac_Cl_CldG = frac_Cl_CldG,
            Br_over_Cl_Cld = Br_over_Cl_Cld)
end

# ═════════════════════════════════════════════════════════════════════════════
# The composition capstone — Gap 3 Task 4 (2026-11-03).  Exported.
# ═════════════════════════════════════════════════════════════════════════════

"""    statechain(sc, c) -> HetScenario

The SET_SO2 state-derivation chain composed: segments ①-④ applied to a
base scenario against the per-tick state dict `c` [molec/cm³] — the layer
refresh's own read, so `(t, c) -> statechain(sc_base, c)` is the intended
seam use (scenario_applier's 2-arg arity).

Gate — the SET_SO2 entry gate (SCF:1078-1085), the same predicate
`_kcl_chain` re-tests downstream on the OVERRIDDEN scenario: FC > 1e-4 ∧
T > 258 ∧ LWC(①) > 1e-20 ∧ SO2·(1/NUMDEN) > MINDAT_VV.  The ①-DERIVED
LWC is gated, not `sc.LWC`; there is no `h > 0` term here (h is what the
gate-ON branch computes — the Fortran tests the SO2 v/v floor before it
ever solves for pH).  Gate OFF → phCloud = 0.0 (SCF's UNCONDITIONAL entry
zeroing :1006-1007 — falsifies the earlier previous-tick-persistence
reading of SCF:1081-1085; the K dump pins pHCloud = 0 at the gate-off
hours) and H_conc_lCl = 1.0 = 10⁰ on it; MnII/FeIII keep base (SET_SO2
writes them gate-on only and the zeroing list spares them — persistence
is genuinely theirs), but LWC carries the ①-derived value: a dry QL≈0
drives it ≤1e-20, closing `_kcl_chain`'s consumer gate (kcld.jl) → the
six K_CLD rows are structurally zero — faithful to the Fortran's
unconditional K_CLD entry zeroing (SCF:1006-1034).  Gate ON → ② ions →
③ metals → ④ the GET_HPLUS Newton with SO2_AfterSS = SO2·CNVFAC passed
through the `SO2` KEYWORD (the c4 ruling — SO2 is a state tracer, read
from `c` exactly as `_kcl_chain` reads it) — then phCloud = −log10(h)
(SCF:1259) and the derived cloud fields override the base.  Segments ⑤
(halides) and ⑤b (cloud family) apply in BOTH branches — their Fortran
home is SetStateHet, unconditional (see their docstrings).

KaqHMS/KaqHMS2 derive in BOTH branches — their Fortran home is SetHetState's
AEROSOL channel (fullchem_HetStateFuncs.F90 :717-731), which sits OUTSIDE
the SET_SO2 gate:  KaqHMS = KHMS(T)·Kw1(T)/Hplus_a (:724),  KaqHMS2 =
KHMS2(T)·dOH with dOH = 10^(−14+pH_a)/RHO_num (:163, :730-731), over the
file's precomputed T298_over_TK_m1 = 298.15/T − 1 (the same AQCHEM-tref
form kcld.jl's KHMS/Kw1/KHMS2 carry; NOT the GET_HPLUS exp(D·(1/T − 1/298))
set above).  ★ pH_a = State_Chm%AteAeropH, which the KPP box closure NEVER
fills: pH_a = 0 → Hplus_a = 1 mol/L, hydroxide = 1e-14 — the documented
artifact, spec §6.5 ruling (a); real aerosol pH is Gap 4.  At the t=0
oracle state (T = 298) this yields KaqHMS = 3.5325e-11 / KaqHMS2 =
1.0733e-25 — the host_t0_rates.csv archive values, NOT the het_box driver's
so2mp literals (3.6e-7 / 1.08e-21), which assumed pH_a = 4.  RHO_num =
State_Met%AIRNUMDEN (:159) — the scenario's NUMDEN carrier."""
function statechain(sc::HetScenario, c)
    met = statechain_met(sc)                      # ① LWC/AIRDEN/P_atm
    so2 = get(c, "SO2", 0.0)                      # state read, like _kcl_chain
    # — KaqHMS/KaqHMS2, both branches (AEROSOL channel, outside the gate) —
    tref = 298.15 / sc.T - 1.0                    # T298_over_TK_m1 (:718)
    KHMS  = 3.6e3 * exp(-15.09 * tref)
    Kw1   = 1.0e-14 * exp(-22.51 * tref)
    KHMS2 = 2.65e8 * exp(-5.03 * tref)
    pH_a = 0.0                                    # AteAeropH never filled (§6.5 a)
    Hplus_a   = 10.0^(-pH_a)                      # :162 — exactly 1 mol/L
    hydroxide = 10.0^(-14.0 + pH_a)               # :163 — exactly 1e-14
    dOH = hydroxide / sc.NUMDEN                   # :730 (RHO_num = NUMDEN, :159)
    KaqHMS  = KHMS * (Kw1 / Hplus_a)              # :724
    KaqHMS2 = KHMS2 * dOH                         # :731
    # — ⑤ halide/sea-salt composition, both branches (HSF:800/:803,
    #   outside the SET_SO2 gate — see statechain_halides) ————————————
    hal = statechain_halides(sc, c)
    # — the SET_SO2 entry gate (SCF:1078-1085) on the ①-derived LWC ————
    if sc.CldFr > 1.0e-4 && sc.T > 258.0 && met.LWC > 1.0e-20 &&
       so2 * (1.0 / sc.NUMDEN) > MINDAT_VV
        ions = statechain_ions(sc, c, met.LWC)    # ② the ten ion inputs
        mets = statechain_metals(sc, ions.DUST)   # ③ Mn(II) / Fe(III)
        cnvfac = 1.0e3 * AIRMW_GEOS / (met.AIRDEN * AVO)   # SCF:1024
        h = get_hplus(met.P_atm, sc.T, met.LWC, ions;     # ④ the Newton
                      SO2 = so2 * cnvfac)         # SO2_AfterSS (:1026, keyword)
        # pHCloud = −log10(HPLUS) — SCF:1259 verbatim, the write SetStateHet
        # reads same-tick (driver :71-73); H_conc_lCl = 10^(−pHCloud) (HSF:
        # 213) — the Fortran's full round trip, kept bit-for-bit.
        pH_cloud = -log10(h)
        cld = statechain_cld(sc, c, pH_cloud)   # ⑤b on the gate-on pH
        return with_overrides(sc; LWC = met.LWC, phCloud = pH_cloud,
                              MnII = mets.MnII, FeIII = mets.FeIII,
                              KaqHMS = KaqHMS, KaqHMS2 = KaqHMS2,
                              hal..., cld..., H_conc_lCl = 10.0^(-pH_cloud))
    else
        # LWC carries the ①-derived value even gate-off: a dry QL≈0 makes it
        # ≤1e-20, closing `_kcl_chain`'s consumer gate (kcld.jl, sc.LWC > 1e-20
        # conjunct) → the six K_CLD rows structurally zero — faithful to the
        # Fortran's unconditional entry zeroing of K_CLD on the early return
        # (SCF:1006-1034, `K_CLD = 0.0_fp` :1032).  phCloud = 0.0: SCF's
        # UNCONDITIONAL entry zeroing (:1006-1007 `State_Chm%pHCloud = 0`,
        # `HPlusCloud = 0`) — the gate-off member is 0, NOT the previous
        # tick's value (the pre-⑤b persistence claim was wrong; K dump pins
        # pHCloud = 0 at 24/96 h).  H_conc_lCl = 10⁰ = 1 (HSF:213 on the
        # zeroed member).  MnII/FeIII keep base — SET_SO2 writes them only
        # gate-on and the entry zeroing does NOT list them, so previous-tick
        # persistence is genuinely theirs.
        cld = statechain_cld(sc, c, 0.0)        # ⑤b on the entry-zeroed pH
        return with_overrides(sc; LWC = met.LWC, phCloud = 0.0,
                              KaqHMS = KaqHMS, KaqHMS2 = KaqHMS2,
                              hal..., cld..., H_conc_lCl = 1.0)
    end
end
