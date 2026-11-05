# ═════════════════════════════════════════════════════════════════════════════
# Segments ② + ③ — the ten ion-balance inputs (statechain_ions) and the
# transition metals (statechain_metals).  Chain map: statechain_met.jl.
# ═════════════════════════════════════════════════════════════════════════════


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
