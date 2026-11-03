
# ═════════════════════════════════════════════════════════════════════════════
# The SET_SO2 state-derivation chain — segment ① (met: LWC/AIRDEN/P_atm) and
# segment ② (the ten ion-balance inputs).  Gap 3 Task 2 (2026-11-03);
# SCF = origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_SulfurChemFuncs.F90
# (the real-Fortran reference box drives these same lines per tick — see
# docs/kpp_box_phase2_het_derivation_chain.md §3).  Segments ③ (metals) and
# ④ (GET_HPLUS) land in later tasks; nothing here is exported.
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
