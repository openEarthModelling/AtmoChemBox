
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
# the pHCloud pH-value semantics) from fullchem_HetStateFuncs.F90; ⑤c
# (`statechain_siv`, fix ③ 2026-11-04) appends the HSO3⁻/SO3²⁻ cloud
# speciation members.  See their docstrings.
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
segment ⑤b (`statechain_cld`) — and the HSO3/SO3 cloud speciation reads,
formerly deferred, now segment ⑤c (`statechain_siv`, fix ③ 2026-11-04).
The ⑤-era phCloud semantic seam (Fortran passes the pH VALUE into
Gam_ClNO2's H⁺ slot; Julia's field was H⁺-semantic) is CLOSED by ⑤b:
`phCloud` now carries the pH value everywhere (see common.jl).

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

"""    _calc_kh(K0, CR, TK) -> KH [mol/(L·atm)]

CALC_KH verbatim (henry_mod.F90:111, on the module constants :53-55):
`KH = K0·exp(CR·(1/TK − 1/298.15))·R·TK/ATM`.  ★ K0 == 0 is the hard-fail
early return (:104-108): RC = −999, KH = −999, no abort — callers that
never check RC (SetStateHet's gamma chain, HSF:612) see the −999 flow
through.  Shared by ⑤b's `_l2g_halide` and ⑥'s gamma_SO2 chain (the one
Fortran home, henry_mod.F90 — extract 2026-11-04; bit-identical to the
former inline copies)."""
_calc_kh(K0::Float64, CR::Float64, TK::Float64) =
    K0 == 0.0 ? -999.0 :
    K0 * exp(CR * (1.0 / TK - 1.0 / HENRY_TREF)) * HENRY_R * TK / HENRY_ATM

"""    _calc_heff(pKa, pH, KH) -> HEFF [mol/(L·atm)]

CALC_HEFF verbatim (henry_mod.F90:199-202): HEFF = KH, dissociation boost
`(1 + 10^(pH−pKa))` only when `pH > 0 ∧ pKa > −100` (negative pKa allowed,
missing values −999 skipped)."""
function _calc_heff(pKa::Float64, pH::Float64, KH::Float64)
    HEFF = KH
    if pH > 0.0 && pKa > -100.0
        HEFF = KH * (1.0 + 10.0^(pH - pKa))
    end
    return HEFF
end

"""    _l2g_halide(K0, CR, pKa, TK, H2OLIQ, pH) -> L2G [1]

Compute_L2G_Local (HSF:1214-1276) = CALC_KH (henry_mod.F90:111) → CALC_HEFF
(:199-202) → L2G = HEFF·H2OLIQ, verbatim (through the shared `_calc_kh`/
`_calc_heff`, extracted 2026-11-04 — bit-identical arithmetic).  ★ The
pH > 0 gate is the box-relevant one: gate-off ticks carry pHCloud = 0 (the
SCF entry zeroing), and Calc_Heff's `pH > 0` test FAILS → NO dissociation
boost (HEFF = KH) — the halide cloud concs collapse to the plain-Henry
value, exactly the Fortran's gate-off arithmetic."""
function _l2g_halide(K0::Float64, CR::Float64, pKa::Float64, TK::Float64,
                     H2OLIQ::Float64, pH::Float64)
    return _calc_heff(pKa, pH, _calc_kh(K0, CR, TK)) * H2OLIQ   # HSF:1271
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
the HSO3/SO3 cloud speciation reads (SetStateHet :197-201) — formerly
deferred, now segment ⑤c (`statechain_siv`, fix ③ 2026-11-04)."""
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
# Segment ⑤c — the HSO3⁻/SO3²⁻ cloud speciation family (fix ③, 2026-11-04;
# docs/het_parity_closeout_design.md §5).  The ⑤/⑤b docstrings deferred
# exactly these reads; with the cloud composition live the residual HOBr
# family (dump rows 0.89-1.07, HOBrUptkByBrSALA 1.09-1.14× over 0.5-4 h)
# traced to the PLACEHOLDER literals this segment replaces: Gam_HOBr_Cld's
# k_tot = k_Cl+k_Br+2.6e7·HSO3_aq+5.0e9·SO3_aq (RLF:1734-1738) ran with
# 3e-6/5e-8 mol/L placeholders (~78+250 s⁻¹) where the real deplete t=0
# state carries ~7.5e-9/5.5e-13 (~0.18+2.8e-3 s⁻¹) — k_tot inflated ~19×,
# deflating every branch ratio and thinning the resistor for ALL six
# CloudHet-inline HOBr rows, and Gam_HOCl_Cld's k_SO3 = 2.8e5·TSO3_aq
# (RLF:2235) likewise for the HOCl cloud rows.
# ═════════════════════════════════════════════════════════════════════════════

"""
    statechain_siv(sc, c) -> (HSO3_aq, SO3_aq, TSO3_aq, frac_HSO3_aq,
                              frac_SO3_aq, HSO3m, SO3mm)

Segment ⑤c — the seven S(IV) cloud members SetStateHet derives from the
SET_SO2/sulfate chain (the fix ③ family; SCF =
fullchem_SulfurChemFuncs.F90, HSF = fullchem_HetStateFuncs.F90, both
14.8.0):

  HSO3_aq /    SCF:1010-1011 entry-init 1e-32 UNCONDITIONALLY, then the
  SO3_aq       gate-open writeback (:1575-1576) of AQCHEM_SO2's HSO3aq =
               SIV·XHSO3 / SO3aq = SIV·XSO3 (:3363/:3366) over SIV =
               FHCSO2·XSO2g·SO2·P (:3359) — every input already lives in
               `_kcl_chain` (kcld.jl), whose extended return carries
               SIV/hso3/so3.  Gate-off keeps the 1e-32 entry values (the
               VERBATIM convention, chosen over the equivalent design-doc
               "0": SetStateHet's consumers run on them either way and
               1e-32 is what State_Chm actually holds).
  TSO3_aq      HSF:199 — HSO3_aq + SO3_aq, unconditional.
  frac_*_aq    HSF:200-201 — SafeDiv(x, TSO3_aq, 0): exactly 0.5/0.5 on
               the gate-off 1e-32 pair, ~0.99994/6e-5 at the deplete t=0
               pin (pH 3.04 → HSO3⁻ dominates).
  HSO3m /      HSF:763-787 — SafeDiv(SafeDiv(x_aq·1e-3·AVO·QL·AIRDEN·
  SO3mm        1e-3, CLDF, 0), C(ind_SO2), 0), also unconditional (it
               runs on the 1e-32 entry values when the gate was off —
               ~1e-18 scale, numerically inert).  The inner quotient is
               x_aq·1e-3·AVO·LWC on the scenario's LWC carrier (segment
               ①'s QL·AIRDEN·1e-3/CLDF form — the same SafeDiv by the
               cloud fraction; ≤1 ulp off the HSF inline association).

Consumers (NO template edits — all already wired): Gam_HOBr_Cld reads
HSO3_aq/SO3_aq raw into k_tot and every branch denominator (RLF:1698-1750;
all six CloudHet-inline HOBr rows' kIIR1Ltd folds :1838/:1901/:1961/:2021/
:2081/:2141, plus HOBrUptkByHSO3m/SO3mm's brLiq :2168/:2201), Gam_HOCl_Cld
reads TSO3_aq (RLF:2235), the HOCl SO2 rows branch on frac_*_aq (:2471/
:2500) and multiply the HSO3m/SO3mm tail after kIIR1Ltd (:2479/:2508) —
gammas.jl/terms.jl/uptake.jl resolve them from the scenario per tick.

Precondition: `sc` carries the gate-consistent members — phCloud (gate-on
−log10(h) / gate-off 0.0) and the ①-derived LWC — exactly what the capstone
passes; `_kcl_chain` re-tests the entry gate on them (gate-on it always
reopens: pH ≥ 1 > 0, LWC > 1e-20, SO2 v/v > 1e-20).  `c` is the state dict
[molec/cm³] the refresh walk hands the scenario closure."""
function statechain_siv(sc::HetScenario, c)
    ch = _kcl_chain(sc, c)
    so2c = get(c, "SO2", 0.0)                # C(ind_SO2) (HSF:771/:785)
    # gate-off: State_Chm holds the SCF:1010-1011 entry values — SetStateHet
    # derives every member on them regardless (all copies UNCONDITIONAL)
    hso3 = ch === nothing ? 1.0e-32 : ch.hso3
    so3  = ch === nothing ? 1.0e-32 : ch.so3
    tso3 = hso3 + so3                                          # HSF:199
    f_hso3 = _safe_div(hso3, tso3, 0.0)                        # HSF:200
    f_so3  = _safe_div(so3, tso3, 0.0)                         # HSF:201
    hso3m = _safe_div(hso3 * 1.0e-3 * AVO * sc.LWC, so2c, 0.0) # HSF:763-772
    so3mm = _safe_div(so3 * 1.0e-3 * AVO * sc.LWC, so2c, 0.0)  # HSF:777-786
    return (HSO3_aq = hso3, SO3_aq = so3, TSO3_aq = tso3,
            frac_HSO3_aq = f_hso3, frac_SO3_aq = f_so3,
            HSO3m = hso3m, SO3mm = so3mm)
end

# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑥ — the gamma_SO2 derivation chain (fix ②, 2026-11-04; design doc
# docs/het_parity_closeout_design.md §4).  Same Fortran home as ⑤/⑤b
# (SetStateHet's AEROSOL channel): the five SO2uptkBy* uptake γ's, each a
# resistor model γ = 1/(1/MACOEFF + val2/val3) over Henry partitioning,
# aqueous S(IV) speciation, ionic-strength corrections and the Fuchs
# ReactoDiff_Corr — transcribed verbatim from HSF.
# ═════════════════════════════════════════════════════════════════════════════

# ★ BOX gas constants — the KPP box fills gckpp's FOUR_RGASLATM_T /
# EIGHT_RSTARG_T from ITS OWN literals (kpp_box_driver.F90:189-190,
# fill_met_globals :1026-1027; t0_hetrow_dump.F90:86-87), NOT
# physconstants (RSTARG 8.3144598) and NOT common.jl (RSTARG 8.31446 /
# RGASLATM 8.206e-2 — 3.7e-4 rel off the box values; reusing them would
# miss every gamma mirror).  Segment-local, per the two-constant-sets
# doctrine (§2 item 3): a third Fortran home, its own literals.
const BOX_RGASLATM_L = 8.2057e-2     # [L·atm/(mol·K)] — FOUR_RGASLATM_T/4/T
const BOX_RSTARG_L   = 8.3145        # [J/(mol·K)]     — EIGHT_RSTARG_T/8/T
# the glue's PMID_DRY rides PhysConstants RSTARG (kpp_box_host_glue.F90:327-
# 328) — ★ deliberately NOT statechain_met's common.jl RSTARG (8.31446,
# 2.4e-8 rel): two Fortran homes again.  SIV_a ∝ PATM.
const GLUE_RSTARG    = 8.3144598
const R_HSF          = 0.08205       # HSF:147 local R [atm·L/(mol·K)]
const INV_T297_HSF   = 1.0 / 297.0   # HSF:148 Inv_T297 (kTMI6/kTMI7)
const KSP_FEOH3_HSF  = 2.6e-38       # HSF:164 KspFeOH3
const KSP_MNOH2_HSF  = 1.6e-13       # HSF:165 KspMnOH2
# species-database Henry constants (glue ruling C, kpp_box_host_glue.F90:
# 258-269 pushes SpcData Henry_K0/CR into HENRY_K0/CR).  ★ NO2 carries NO
# Henry_K0/CR in the 14.8.0 species_database.yml ⇒ the glue fills 0 ⇒
# CALC_KH's K0==0 early return gives KH_NO2 = −999 (henry_mod.F90:104-108),
# and HSF:612 NEVER checks RC — the −999 flows into gamma_NO2 verbatim,
# which comes out NEGATIVE so Ars_L1k's signed γ<1e-30 guard zeroes the
# row (KPP r_887 = 0 at every state).  Transcribed as-is; inventing a
# Henry constant for NO2 would leave a wrong nonzero row.
const HENRY_K0_H2O2_HSF = 8.3e4
const HENRY_CR_H2O2_HSF = 7400.0
const HENRY_K0_O3_HSF   = 1.01325e-2
const HENRY_CR_O3_HSF   = 2800.0
const HENRY_K0_NO2_HSF  = 0.0        # absent in the DB — the −999 trap
const HENRY_CR_NO2_HSF  = 0.0
const MW_SO2_G          = 64.04      # species_database.yml SO2 MW_g

"""    statechain_so2_gammas(sc, c) -> (gamma_SO2_TMI, gamma_SO2_H2O2,
                                      gamma_SO2_O3, gamma_SO2_NO2,
                                      gamma_SO2_CH2O)

Segment ⑥ — the five SO2uptkBy* uptake γ's, HSF:290-749 verbatim (consumer
fullchem_RateLawFuncs.F90:1195-1315 = RCONST 884-888; the YAML rows' γ refs
resolve these scenario fields at refresh tick).  Every γ is the resistor
form `1/(val1 + val2/val3)`: val1 = 1/MACOEFF (mass accommodation), val2 =
speed/((4·R·H)·√(D_a·kchem)) (gas+Henry film), val3 = ReactoDiff_Corr
(AeroRadi(SUL), √(D_a/kchem)) (Fuchs sphere correction) — each family's
own kchem:

  TMI   HSF:428-493 — kTMI6·Hplus_a^-0.74·(MnII_a·FeIII_a) (pH ≤ 4.2
        branch; kTMI7·Hplus_a^0.67 else), ionic ff 10^(-4√I/(1+√I));
        HEFF = the same inline HCSO2_a formula as :255-257 (the :463-465
        K0/CR/pKa reads are dead — recomputed before use)
  H2O2  HSF:495-552 — (kH2O2·Hplus_a·HSO3aq_a)/(1+13·Hplus_a) [M⁻¹s⁻¹],
        kH2O2 on 1/298.0 (:507 — ★ NOT 298.15), ff the Cai A/B/Beta form;
        ★ val1H2O2 = 1/MACOEFF_SO2 (:504 — SO2's coefficient, not
        H2O2's; numerically equal, transcribed verbatim); KH via CALC_KH
        (species DB 8.3e4/7400) → CALC_HEFF(pKa 11.75) — pH_a = 0 fails
        the pH>0 gate ⇒ NO boost, HEFF = KH; the l_r/val3 terms use
        D_aSO2 (the SO2 diffusivity), not a peroxide one
  O3    HSF:554-599 — (KO0·SO2aq_a + kO1·HSO3aq_a + kO2·SO3aq_a)·
        (1+1.94·IONIC_cMAX), plain KH_O3 (CALC_KH, DB 1.01325e-2/2800 —
        no CALC_HEFF), D_aO3 = 1.10e-2·exp(−1896/T)
  NO2   HSF:601-644 — kNO2·SIV_a (kNO2 = 2.0e6 on the pH<5 branch;
        1.67e7 above 5.8, linear between), KH_NO2 = −999 (see the const
        block) ⇒ γ < 0 ⇒ the row's Ars_L1k γ<1e-30 guard zeroes it
  CH2O  HSF:646-714 — (k9·HSO3aq_a + k10·SO3aq_a)·ff (Cai form),
        KH_CH2O = 2.5·exp(21.6·tref) inline; Khc1 (:679) is computed and
        never used — dead, noted for line correspondence

Shared aqueous frame (HSF:243-308): the AQCHEM-form tref = 298.15/T−1 and
Ks1/Ks2/HCSO2_a locals (1.30e-2/6.75, 6.31e-8/5.05, 1.22/10.55 — the same
VALUES as kcld.jl's `_kcl_chain` set but HSF's own home, so function-LOCAL
here, shadowing nothing: the module-level Ks1/Ks2 are the GET_HPLUS set),
HEFF_a, the S(IV) speciation fractions XSO2aq/XHSO3/XSO3 (:267-269),
SIV_a = HEFF_a·XSO2g_a·H%SO2·PATM (:281) with H%SO2 = C(SO2)·CNVFAC (:237,
the glue isomorphism) and PATM on the glue's PhysConstants RSTARG (:264 —
GLUE_RSTARG above).

★ Frame artifacts (the KPP box IS the comparison target — derive, don't
replay; each collapses a whole block, all documented §6.5-style):
  pH_a = 0     AteAeropH never filled (:161) ⇒ Hplus_a = 1 mol/L,
               hydroxide = 1e-14 (:162-163) — the same class as ⑤'s
               H_conc_SSA and the capstone's KaqHMS h_a; CALC_HEFF boost
               OFF, kNO2 pH<5 branch, kchemTMI pH≤4.2 branch, H2O2
               denominator 1+13 = 14
  ALWC = 0     AteAeroH2O never filled (:272-278, µg/m³ → m³/m³ ×1e-12;
               the timeline's aWater/xH2O columns are different arrays)
               ⇒ the ENTIRE aerosol Fe/Mn block (:310-425) is skipped by
               its ALWC>0 guards ⇒ MnII_a = FeIII_a = 0 ⇒ kchemTMI = 0 ⇒
               gamma_TMI = 1/(1/0.11) = MACOEFF_SO2 exactly; also
               XSO2g_a = 1.  The block is transcribed in full under its
               guards (PM2.5 dust 0.546·bin4 + Cai Mn_nat 3.0e-3 — ★ NOT
               segment ③'s all-bins/Fe÷50 SET_SO2 family; pFe via
               chain_conc) so a future filled AteAeroH2O lights it up.
               `MnII = Mn_d` (:413) reads a never-assigned local and
               stores nowhere — dead upstream, not ported.
  SO2 < 0      Julia-only robustness clamp on SIV_a (max(·,0)) — the
               Rodas5P zero-crossing at fuel exhaustion; the kchem = 0
               SafeDiv branch's own limits, NOT a Fortran path (KPP's SO2
               never goes negative; its SQRT(negative) would be NaN)
  IONIC_a = 0  AteIONIC never filled (:298) ⇒ every ionic-strength ff is
               exactly 1 (caps transcribed anyway: aMAX 1, eMAX 5,
               cMAX 1.2, bMAX 16)
  speed        √(EIGHT_RSTARG_T/(π·M_SO2))·100 on the BOX literals
               (BOX_RSTARG_L; M_SO2 = 64.04e-3), NOT common.jl RSTARG

Domain: the five H%gamma_SO2_* members are written UNCONDITIONALLY
(HSF:745-749 — SetStateHet, outside the SET_SO2 gate), so the capstone
applies this segment in BOTH branches.  The RH≥50 gate at :736-742 guards
ONLY the State_Chm%GammaSO2 EXPORT (a diagnostic the box never reads) —
deliberately NOT ported; the rows carry their own `rh>=50` YAML gate.

Validated against the KPP pinned-state dump (2026-11-04): at the pin state
(T 298, NUMDEN 2.4627323169656582e19, SO2 9.850929109191465e9, SUL/ORC
2e-7/5e-7 cm²/cm³, r 0.8e-5 cm) the chain gives γ_TMI = 1/(1/0.11),
γ_H2O2 ≈ 5.8157e-7, γ_O3 ≈ 2.8581e-14, γ_NO2 ≈ −8.2520e-9, γ_CH2O ≈
5.1375e-22 — reproducing ALL five KPP RCONST pin rates (r_886 5.7738279061970966e-04,
r_884 3.2427751079456192e-19, r_885 1.5936582528542024e-26, r_887 0,
r_888 2.8646286086837995e-34) to ≤3e-9 rel."""
function statechain_so2_gammas(sc::HetScenario, c)
    TK = sc.T
    # — the frame's degenerate host inputs (see docstring) ——————————————
    pH_a = 0.0                                   # AteAeropH never filled
    Hplus_a = 10.0^(-pH_a)                       # :162 — exactly 1 mol/L
    hydroxide = 10.0^(-14.0 + pH_a)              # :163 — exactly 1e-14
    ALWC = 0.0                                   # AteAeroH2O never filled
    IONIC_a = 0.0                                # AteIONIC never filled
    # — shared aqueous frame (HSF:243-308) ————————————————————————————————
    tref = 298.15 / TK - 1.0                     # T298_over_TK_m1 (:245)
    Ks1 = 1.30e-2 * exp(6.75 * tref)             # :250 (HSF locals — NOT
    Ks2 = 6.31e-8 * exp(5.05 * tref)             # :251  the GET_HPLUS set)
    HCSO2_a = 1.22 * exp(10.55 * tref)           # :255
    HEFF_a = HCSO2_a * (1.0 + Ks1 / Hplus_a + Ks1 * Ks2 / (Hplus_a * Hplus_a))
    airden = _airden(sc)                         # State_Met%AIRDEN (glue)
    PATM = airden * GLUE_RSTARG * TK * 10.0 / AIRMW_GEOS / 1013.25   # :264
    cnvfac = 1.0e3 * AIRMW_GEOS / (airden * AVO) # :160
    SO2_vv = get(c, "SO2", 0.0) * cnvfac         # H%SO2 (:237)
    XSO2g_a = 1.0 / (1.0 + HEFF_a * R_HSF * TK * ALWC)                # :280
    SIV_a = HEFF_a * XSO2g_a * SO2_vv * PATM     # :281
    # ★ Julia-side robustness guard (documented deviation, 2026-11-04):
    # SO2_vv tracks the LIVE tracer, and Rodas5P crosses zero at fuel
    # exhaustion (the pre-fix deplete box ended at SO2 = −7.5e3 — a solver
    # artifact ~12 orders under the 1.22e9 state); a negative SIV_a would
    # make every kchemH2O2/O3/NO2/CH2O negative and sqrt() throw where the
    # Fortran's own SQRT(negative-real) path yields NaN — a state the KPP
    # reference never visits (its SO2 stays ≥ +1.7e-6).  Clamping SIV_a at
    # 0 reproduces the Fortran's own kchem = 0 SafeDiv branch (no gas SO2
    # → no aqueous S(IV) → γ = macoeff-only), the continuous limit.
    SIV_a = max(SIV_a, 0.0)
    XSO2aq_a = 1.0 / (1.0 + Ks1 / Hplus_a + Ks1 * Ks2 / (Hplus_a * Hplus_a))
    XHSO3_a = 1.0 / (1.0 + Hplus_a / Ks1 + Ks2 / Hplus_a)             # :268
    XSO3_a = 1.0 / (1.0 + Hplus_a / Ks2 + Hplus_a * Hplus_a / (Ks1 * Ks2))
    HSO3aq_a = SIV_a * XHSO3_a                   # :284 [M]
    SO3aq_a = SIV_a * XSO3_a                     # :287 [M]
    SO2aq_a = SIV_a * XSO2aq_a                   # :288 [M]
    # — constants shared by the five resistors (HSF:290-308) ————————————
    MACOEFF_SO2 = 0.11                           # :291
    MACOEFF_NO2 = 2.0e-4                         # :292
    MACOEFF_O3 = 2.0e-3                          # :293
    MACOEFF_CH2O = 0.04                          # :295
    M_SO2 = MW_SO2_G * 1.0e-3                    # :301 = :460
    four_rglatm = 4.0 * BOX_RGASLATM_L * TK      # FOUR_RGASLATM_T (box)
    speed = sqrt(8.0 * BOX_RSTARG_L * TK / (pi * M_SO2)) * 100.0      # :302
    D_aSO2 = 1.32e-5                             # :305 = :466
    D_aO3 = 1.10e-2 * exp(-1896.0 / TK)          # :306
    D_aNO2 = 2.0e-5                              # :307
    D_aCH2O = 1.52e-6                            # :308
    xR_SUL = sc.xRadi[_SURF_IDX["SUL"]]          # AeroRadi(SUL) (:485 …)

    # — aerosol Fe/Mn block (HSF:320-425): every dissolved branch sits —
    #   behind an ALWC > 0 guard, so the box frame (ALWC = 0) skips them
    #   all — MnII_a = FeIII_a = 0, gamma_TMI's aqueous term 0.  PM2.5
    #   dust (:320-329 — bins 1-3 + 0.546·bin4, DSTbin1's MW_g — the same
    #   DB value as ③'s MW_DST_G), Cai Mn_nat (:339 — 3.0e-3 of dust, NOT
    #   segment ③'s Fe/50), pFe via chain_conc (:342-347, ruling B — the
    #   same read as ③ :150; AD/AIRVOL = AIRDEN in the box). ————————————
    _conc = merge(sc.chain_conc, c)              # chain-only species (③'s
    g(nm) = get(_conc, nm, 0.0)                  #   ruling-B pattern)
    DUST_PM25 = (g("DSTbin1") + g("DSTbin2") + g("DSTbin3") +
                  g("DSTbin4") * 0.546) * 1.0e15 * MW_DST_G / AVO
    Fe_nat = DUST_PM25 * 35.0e-3                 # :334
    Mn_nat = DUST_PM25 * 3.0e-3                  # :339 (Cai et al.)
    Fe_ant = get(sc.chain_conc, "pFe", 0.0) * cnvfac * 1.0e12 * airden /
             (AIRMW_GEOS / MW_PFE_G)             # :342-347
    Mn_ant = Fe_ant / 10.0                       # :351 (code /10)
    Mn_tot = Mn_ant + Mn_nat                     # :354
    Fe_tot = Fe_ant + Fe_nat                     # :355 (unused downstream)
    Mn_d_a = 0.0                                 # :363
    MnII_max = 0.0                               # :312
    if ALWC > 0.0                                # :364 — dead in the box
        MnII_max = Mn_tot * 1.0e-9 / 54.94 / ALWC * 1.0e-3
        MnII_max = MnII_max * 0.5                # :367-368
        Mn_d_a = min(KSP_MNOH2_HSF / hydroxide^2, MnII_max)   # :370-373
    end
    Fe_d_a = 0.0                                 # :378
    FeIII_max = 0.0                              # :312
    if ALWC > 0.0                                # :379 — dead in the box
        Fe_d_ant_a = Fe_ant * 1.0e-9 / MW_PFE_G / ALWC * 1.0e-3
        Fe_d_nat_a = Fe_nat * 1.0e-9 / MW_PFE_G / ALWC * 1.0e-3
        FeIII_max = (Fe_d_ant_a * 0.1) + (Fe_d_nat_a * 0.1)   # :395 (★ the
        if sc.SUNCOS > 0.0                       #  solubility split is NOT
            FeIII_max = FeIII_max * 0.1          #  ③'s 10 %/1 % — both 0.1)
        else
            FeIII_max = FeIII_max * 0.9          # :397-405
        end
        Fe_d_a = min(KSP_FEOH3_HSF / hydroxide^3, FeIII_max)  # :407-408
    end
    MnII_a = Mn_d_a                              # :414
    FeIII_a = Fe_d_a                             # :415

    # — resistor shared pieces ————————————————————————————————————————————
    inv_tk = 1.0 / TK                            # :244 Inv_TK
    # gamma = 1/(val1 + val2/val3), Fortran's own SafeDiv chain (:492-493)
    resistor(val1, val2, val3) =
        _safe_div(1.0, val1 + _safe_div(val2, val3, 0.0), 0.0)
    val2(speed, fourRH, kchem) =                 # :477-478 form
        _safe_div(speed, (fourRH) * sqrt(D_aSO2 * kchem), 0.0)

    # — TMI (HSF:428-493) —————————————————————————————————————————————————
    val1TMI = 1.0 / MACOEFF_SO2                  # :432
    IONIC_aMAX = min(IONIC_a, 1.0)               # :434-437
    ff = 10.0^(-4.0 * (sqrt(IONIC_aMAX) / (1.0 + sqrt(IONIC_aMAX))))  # :443
    kTMI6 = 3.72e7 * exp(-8431.6 * (inv_tk - INV_T297_HSF))            # :448
    kTMI7 = 2.51e13 * exp(-8431.6 * (inv_tk - INV_T297_HSF))           # :449
    if pH_a <= 4.2                               # :451 (the box branch)
        kchemTMI = kTMI6 * Hplus_a^(-0.74) * (MnII_a * FeIII_a)
    else
        kchemTMI = kTMI7 * Hplus_a^0.67 * (MnII_a * FeIII_a)
    end
    kchemTMI = kchemTMI * ff                     # :458
    HEFF = HCSO2_a * (1.0 + Ks1 / Hplus_a + Ks1 * Ks2 / (Hplus_a * Hplus_a))
    dummy = _safe_div(D_aSO2, kchemTMI, 0.0)     # :479
    l_r = sqrt(dummy)
    val3TMI = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0          # :483
    gammaTMI = resistor(val1TMI, val2(speed, four_rglatm * HEFF, kchemTMI),
                        val3TMI)

    # — H2O2 (HSF:495-552) ————————————————————————————————————————————————
    IONIC_eMAX = min(IONIC_a, 5.0)               # :498-501
    val1H2O2 = 1.0 / MACOEFF_SO2                 # ★ :504 — SO2's macoeff
    kH2O2 = 7.45e7 * exp(-4430.0 * (inv_tk - 1.0 / 298.0))  # :506 (298.0!)
    kchemH2O2 = (kH2O2 * Hplus_a * HSO3aq_a) / (1.0 + 13.0 * Hplus_a)
    A = 0.509; B = 0.17; Beta = 0.18             # :512-514
    ff = 10.0^(-(2.0 * A * sqrt(IONIC_eMAX)) / (1.0 + B * sqrt(IONIC_eMAX)) +
               2.0 * Beta * IONIC_eMAX)          # :515-517
    kchemH2O2 = kchemH2O2 * ff                   # :519
    dummy = _safe_div(D_aSO2, kchemH2O2, 0.0)    # :522 (★ D_aSO2 here)
    l_r = sqrt(dummy)
    val3H2O2 = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0          # :526
    KH_H2O2 = _calc_kh(HENRY_K0_H2O2_HSF, HENRY_CR_H2O2_HSF, TK)        # :536
    HEFF_H2O2 = _calc_heff(11.75, pH_a, KH_H2O2) # :539 — pH 0: no boost
    gammaH2O2 = resistor(val1H2O2,
                         val2(speed, four_rglatm * HEFF_H2O2, kchemH2O2),
                         val3H2O2)

    # — O3 (HSF:554-599) —————————————————————————————————————————————————
    IONIC_cMAX = min(IONIC_a, 1.2)               # :557-560
    val1O3 = 1.0 / MACOEFF_O3                    # :563
    KH_O3 = _calc_kh(HENRY_K0_O3_HSF, HENRY_CR_O3_HSF, TK)              # :569
    KO0 = 2.40e4                                 # :571
    kO1 = 3.49e12 * exp(-4.83e3 / TK)            # :572
    kO2 = 7.32e14 * exp(-4.03e3 / TK)            # :573
    # :575 — HSF writes the expression as (KO0·SO2aq) + (KO1·HSO3aq) +
    # (KO2·SO3aq); Fortran is case-INsensitive, so its KO1/KO2 are the
    # kO1/kO2 above and KO0 is a distinct live constant on the SO2aq term
    # (validated at the KPP pin: the KO0-live form reproduces r_885 to
    # 2.9e-9 rel, a hypothetical dead-KO0 form is off 11.5×).
    kchemO3 = (KO0 * SO2aq_a) + (kO1 * HSO3aq_a) + (kO2 * SO3aq_a)      # :575
    ff = 1.0 + 1.94 * IONIC_cMAX                 # :578-579 (b1 = 1.94)
    kchemO3 = kchemO3 * ff
    dummy = _safe_div(D_aO3, kchemO3, 0.0)       # :585
    l_r = sqrt(dummy)
    val3O3 = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0            # :589
    val2O3 = _safe_div(speed,
                       (four_rglatm * KH_O3) * sqrt(D_aO3 * kchemO3), 0.0)
    gammaO3 = resistor(val1O3, val2O3, val3O3)

    # — NO2 (HSF:601-644) —————————————————————————————————————————————————
    val1NO2 = 1.0 / MACOEFF_NO2                  # :606
    KH_NO2 = _calc_kh(HENRY_K0_NO2_HSF, HENRY_CR_NO2_HSF, TK)  # −999     :612
    if pH_a < 5.0                                # :614 (the box branch)
        kNO2 = 2.0e6
    elseif pH_a > 5.8
        kNO2 = 1.67e7
    else                                         # :620-622 (unreachable
        kNO2 = 2.0e6 + (pH_a - 5.0) * (1.67e7 - 2.0e6) / (5.8 - 5.0)
    end
    kchemNO2 = kNO2 * SIV_a                      # :625
    dummy = _safe_div(D_aNO2, kchemNO2, 0.0)     # :630
    l_r = sqrt(dummy)
    val3NO2 = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0           # :634
    val2NO2 = _safe_div(speed,
                        (four_rglatm * KH_NO2) * sqrt(D_aNO2 * kchemNO2),
                        0.0)                     # :628 — negative (−999)
    gammaNO2 = resistor(val1NO2, val2NO2, val3NO2)

    # — CH2O (HSF:646-714) ————————————————————————————————————————————————
    IONIC_bMAX = min(IONIC_a, 16.0)              # :651-654
    val1CH2O = 1.0 / MACOEFF_CH2O                # :656
    KH_CH2O = 2.5 * exp(21.6 * tref)             # :660
    Khc1 = 2.53e3 * exp(13.48 * tref)            # :679 — computed, never
    #   used (the HCHO-diol equilibrium ratio, dead upstream; line ref)
    k9 = 7.9e2 * exp(-4.9e3 / TK)                # :683
    k10 = 2.5e7 * exp(-1.8e3 / TK)               # :684
    kchemCH2O = (k9 * HSO3aq_a) + (k10 * SO3aq_a) # :685
    A = 0.509; B = 0.17; Beta = 0.18             # :688-690
    ff = 10.0^(-(2.0 * A * sqrt(IONIC_bMAX)) / (1.0 + B * sqrt(IONIC_bMAX)) +
               2.0 * Beta * IONIC_bMAX)          # :691-693
    kchemCH2O = kchemCH2O * ff                   # :695
    dummy = _safe_div(D_aCH2O, kchemCH2O, 0.0)   # :700
    l_r = sqrt(dummy)
    val3CH2O = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0          # :704
    val2CH2O = _safe_div(speed,
                         (four_rglatm * KH_CH2O) * sqrt(D_aCH2O * kchemCH2O),
                         0.0)
    gammaCH2O = resistor(val1CH2O, val2CH2O, val3CH2O)

    return (gamma_SO2_TMI = gammaTMI, gamma_SO2_H2O2 = gammaH2O2,
            gamma_SO2_O3 = gammaO3, gamma_SO2_NO2 = gammaNO2,
            gamma_SO2_CH2O = gammaCH2O)          # HSF:745-749 (both gates)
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
(halides), ⑤b (cloud family), ⑤c (the HSO3⁻/SO3²⁻ speciation members,
fix ③) and ⑥ (the five SO2uptkBy* γ's) apply in BOTH branches — their
Fortran home is SetStateHet, unconditional (see their docstrings).  ⑤c
runs on the gate-consistent intermediate (phCloud/LWC overridden, the
values the refresh-time `_kcl_chain` closures re-derive on the returned
scenario); gate-off it lands on the SCF:1010-1011 entry values (1e-32,
fracs exactly 0.5 — inert, never the placeholder literals).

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
    # — ⑥ the five SO2uptkBy* uptake γ's, both branches (HSF:745-749,
    #   SetHetState-domain — outside the SET_SO2 gate; the RH≥50 export
    #   gate :736-742 is NOT ported, the rows carry their own YAML gate —
    #   see statechain_so2_gammas) ————————————————————————————————————————
    gam = statechain_so2_gammas(sc, c)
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
        # ⑤c the S(IV) speciation members on the gate-consistent scenario
        # (_kcl_chain re-opens on the derived phCloud/LWC — the same values
        # the refresh-time closures see on the returned scenario)
        siv = statechain_siv(with_overrides(sc; phCloud = pH_cloud,
                                            LWC = met.LWC), c)
        return with_overrides(sc; LWC = met.LWC, phCloud = pH_cloud,
                              MnII = mets.MnII, FeIII = mets.FeIII,
                              KaqHMS = KaqHMS, KaqHMS2 = KaqHMS2,
                              hal..., cld..., gam..., siv...,
                              H_conc_lCl = 10.0^(-pH_cloud))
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
        # ⑤c on the same members: SetStateHet's S(IV) copies/derivations are
        # UNCONDITIONAL (HSF:197-201/:763-787), so the SCF:1010-1011 entry
        # values (1e-32/1e-32, fracs exactly 0.5, HSO3m/SO3mm ~1e-18-scale
        # inert) flow through — phCloud = 0 fails _kcl_chain's own gate, the
        # segment's gate-off arm
        siv = statechain_siv(with_overrides(sc; phCloud = 0.0,
                                            LWC = met.LWC), c)
        return with_overrides(sc; LWC = met.LWC, phCloud = 0.0,
                              KaqHMS = KaqHMS, KaqHMS2 = KaqHMS2,
                              hal..., cld..., gam..., siv..., H_conc_lCl = 1.0)
    end
end
