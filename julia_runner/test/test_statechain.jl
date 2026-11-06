# julia_runner/test/test_statechain.jl — the Gap-3 statechain SEAM: the
# scenario arity ((t, c) -> HetScenario beside the constant and t -> sc
# forms, normalized by scenario_applier), the HetScenario QL/chain_conc
# fields the SET_SO2 state-derivation chain will consume, and the
# geos_chem_het_c_species extension (SO4/SO4s/HMS/HCl/HNO3/HCOOH/ACTA — the
# chain's box-constant tracer reads).  Task 2 adds the first two chain
# segments (SCF = fullchem_SulfurChemFuncs.F90, 14.8.0): statechain_met
# (① LWC/AIRDEN/P_atm) and statechain_ions (② the ten ion-balance
# inputs) — mirror tests computed from the same SCF lines, plus the two
# non-mirror anchors (the t=0 oracle LWC; the educt_conc SALACL/SALCCL
# read).  Task 3 appends ③ (statechain_metals, SCF:1281-1344) and ④
# (get_hplus, the GET_HPLUS Newton of SCF:1658-1876 over the k/dk family
# SCF:1890-3114 + CaCO3_PRECIP SCF:3129-3179).  Task 4 appends the
# composition capstone statechain(sc, c) + the L2 t=0 oracle; the seam
# tests must
# behave exactly as before.  ⑤ (statechain_halides) and ⑤b
# (statechain_cld — Cld_Params geometry, CALC_KH/CALC_HEFF Henry, the
# Get_Halide_CldConc partition + split, validated to 16 digits against
# the K dump's pin row, 2026-11-03) append the sea-salt and cloud
# families; the ★phCloud pH-VALUE flip (the State_Chm member semantics)
# rides along — gate-off asserts the SCF:1006 entry zeroing (pHCloud = 0,
# H_conc_lCl = 1), NOT the falsified previous-tick persistence.  ⑤c
# (statechain_siv, fix ③ 2026-11-04) appends the seven HSO3⁻/SO3²⁻ cloud
# members (AQCHEM_SO2 :3346-3366 + HSF:196-201/:761-787; mirror-tested at
# the pin state, gate-off asserts the SCF:1010-1011 entry pair).
#
# Run (Slurm):
#   srun -c 2 --mem=8G julia \
#        --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#        julia_runner/test/test_statechain.jl

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
using .GEOS_Chem_Gas
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Het.jl"))
using .GEOS_Chem_Het
using ChemMechSim
using Test
using .GEOS_Chem_Het: scenario_applier   # the seam under test (module-internal)
using .GEOS_Chem_Het: statechain_met, statechain_ions  # Task 2: SCF segments ① ②

@testset "statechain seam" begin
    # arity dispatch: constant, t->sc, (t,c)->sc
    sc = HetScenario()
    f0 = scenario_applier(sc)
    @test f0(1.0, Dict("SO2"=>1.0)) === sc
    f1 = scenario_applier(t -> sc)
    @test f1(1.0, Dict("SO2"=>1.0)) === sc
    seen = Ref(0.0)
    f2 = scenario_applier((t, c) -> (seen[] = c["SO2"]; sc))
    @test f2(2.0, Dict("SO2"=>7.0)) === sc && seen[] == 7.0
    # c-species extension
    hets = []  # geos_chem_het_c_species base list already carries O3/NIT/SALACL/NITs/SALCCL
    names = geos_chem_het_c_species(hets)
    for nm in ("SO4","SO4s","HMS","HCl","HNO3","HCOOH","ACTA")
        @test nm in names
    end
    @test "SALCCL" in names  # still there from the base list
end

# ═════════════════════════════════════════════════════════════════════════════
# Task 2 — statechain met (①) + ion inputs (②), SCF:1024/1040-1042/1053-1072/
# 1169-1254 verbatim.  Expected values are MIRROR recomputations from the same
# SCF lines (transcription-verification pattern), except the two anchors: (a)
# the t=0 oracle LWC from the real-Fortran chain archive, (b) the SALACL/
# SALCCL educt_conc read.
# ═════════════════════════════════════════════════════════════════════════════
@testset "statechain met + ion inputs (SCF:1024-1254)" begin
    # —— the hand-built state (brief): T=298, NUMDEN=2.46e19, CldFr=0.05, QL=1e-6;
    #    chain-only species (DSTbin1-7/NH3/NH4/SALA/SALC — ruling B, never KPP
    #    species) live in chain_conc; the state dict c carries the KPP tracers
    AVO_T = 6.022140857e23           # PhysConstants AVO (common.jl)
    AIRMW_T = 28.9644                # PhysConstants AIRMW (common.jl AIRMW_GEOS)
    sc = HetScenario(;
        T = 298.0, NUMDEN = 2.46e19, CldFr = 0.05, QL = 1.0e-6,
        chain_conc = Dict(
            "DSTbin1" => 1.0e5, "DSTbin2" => 2.0e5, "DSTbin3" => 3.0e5,
            "DSTbin4" => 4.0e5, "DSTbin5" => 5.0e5, "DSTbin6" => 6.0e5,
            "DSTbin7" => 7.0e5,                           # molec/cm³ each
            "NH3" => 2.0e9, "NH4" => 5.0e8,
            "SALA" => 3.0e8, "SALC" => 6.0e8),
        # distinct SALACL/SALCCL so an argument swap cannot pass silently
        educt_conc = Dict("SALACL" => 3.0e8, "SALCCL" => 5.0e8),
    )
    c = Dict("SO2" => 8.0e9, "SO4" => 1.0e9, "SO4s" => 2.0e8, "HMS" => 3.0e7,
             "HCl" => 2.5e9, "NIT" => 1.5e9, "NITs" => 3.0e8, "HNO3" => 4.0e9,
             "HCOOH" => 5.0e8, "ACTA" => 2.0e8)

    # —— ① met, mirror: AIRDEN (glue :303-310 on SCF:1023 RHO), LWC
    #    (SCF:1053-1072 default-wetdep branch, max(0,·) :1064, SafeDiv/FC
    #    :1072), P_atm (SCF:1040 PATM = PMID_DRY[hPa]/(ATM·1e-2), ATM = 101325
    #    Pa; PMID_DRY ideal-gas on the same AIRDEN, glue :327-328)
    airden_t = 2.46e19 * 1.0e3 * AIRMW_T / AVO_T
    lwc_t    = max(0.0, 1.0e-6 * airden_t * 1.0e-3) / 0.05
    patm_t   = (airden_t * 8.31446 * 298.0 * 10.0 / AIRMW_T) / 1013.25
    met = statechain_met(sc)
    @test met.AIRDEN ≈ airden_t rtol = 1.0e-12
    @test met.LWC    ≈ lwc_t    rtol = 1.0e-12
    @test met.P_atm  ≈ patm_t   rtol = 1.0e-12

    # —— ② the ten ion terms, mirror from the SCF lines.  CNVFAC (SCF:1024) on
    #    the glue-derived AIRDEN; SO4nss :1169-1170, HMSc :1178, TNH3 :1183-1184,
    #    CL :1188-1190, TFA :1195, TAA :1200, TNA :1207-1210, DUST :1228-1237
    #    (MW_g = 29.0, species_database DSTbin1), TDCA :1243, TNO3 :1247-1249.
    #    SALACL/SALCCL come from sc.educt_conc (anchor b) — NOT from c/chain_conc.
    cnvfac_t = 1.0e3 * AIRMW_T / (airden_t * AVO_T)
    so4nss_t = 1.0e3 * (0.7 * 1.0e9 + 2.0e8) / (lwc_t * AVO_T)
    hmsc_t   = 1.0e3 * 3.0e7 * 0.7 / (lwc_t * AVO_T)
    tnh3_t   = (0.7 * 5.0e8 + 2.0e9) * cnvfac_t
    cl_t     = ((0.7 * 3.0e8 + 5.0e8) + 2.5e9) * cnvfac_t
    tfa_t    = 5.0e8 * cnvfac_t
    taa_t    = 2.0e8 * cnvfac_t
    tna_t    = 1.0e3 * (0.7 * 3.0e8 + 6.0e8) * (31.6 * 0.359 / 23.0) /
               (lwc_t * AVO_T)
    dust_t   = (1.0e5 + 2.0e5 + 3.0e5 + 4.0e5 + 5.0e5 + 6.0e5 + 7.0e5) *
               1.0e15 * 29.0 / AVO_T
    tdca_t   = dust_t * 2.22e-15 / lwc_t
    tno3_t   = (4.0e9 + 0.7 * 1.5e9 + 3.0e8) * cnvfac_t
    ions = statechain_ions(sc, c, met.LWC)
    @test ions.SO4nss ≈ so4nss_t rtol = 1.0e-12   # mol/L
    @test ions.HMSc   ≈ hmsc_t   rtol = 1.0e-12   # mol/L
    @test ions.TNH3   ≈ tnh3_t   rtol = 1.0e-12   # v/v
    @test ions.CL     ≈ cl_t     rtol = 1.0e-12   # v/v
    @test ions.TNA    ≈ tna_t    rtol = 1.0e-12   # mol/L
    @test ions.DUST   ≈ dust_t   rtol = 1.0e-12   # ng/m³
    @test ions.TDCA   ≈ tdca_t   rtol = 1.0e-12   # mol/L
    @test ions.TNO3   ≈ tno3_t   rtol = 1.0e-12   # v/v
    @test ions.TFA    ≈ tfa_t    rtol = 1.0e-12   # v/v
    @test ions.TAA    ≈ taa_t    rtol = 1.0e-12   # v/v

    # —— non-mirror anchor (a): the t=0 oracle LWC.  The real-Fortran chain
    #    archive (kpp_reference_box/output/host_t0_rates.csv via
    #    tests/test_host_t0_parity.py, [CHAIN] §5) derived LWC = 2.3698e-8 from
    #    QL = 1e-6 (timeline aLiq), FC = 0.05, AIRDEN from the reference
    #    timeline's OWN t=0 numden 2.4627323169656582e19 (het_box fixed-T/P
    #    ideal gas) — that numden is the oracle instance's AIRDEN-from-NUMDEN,
    #    NOT the rounded 2.46e19 (which sits 1.46e-3 off, outside this gate).
    sc_oracle = HetScenario(T = 298.0, NUMDEN = 2.4627323169656582e19,
                            CldFr = 0.05, QL = 1.0e-6)
    met_o = statechain_met(sc_oracle)
    @test abs(met_o.LWC - 2.3698e-8) <= 1.0e-3 * 2.3698e-8
    # the oracle numden was built from P0 = 101325 Pa / R = 8.31446 / T = 298 —
    # P_atm must round-trip to 1 atm (the glue isomorphism is self-consistent)
    @test met_o.P_atm ≈ 1.0 atol = 1.0e-12

    # —— non-mirror anchor (b): SALACL/SALCCL come from sc.educt_conc — the
    #    state dict and chain_conc deliberately OMIT them (option B: the
    #    reservoirs are external to the gas ODE); CL must still be nonzero and
    #    carry both (reading _conc instead would drop ~22 % of CL here)
    @test ions.CL > 0
    @test ions.CL ≈ ((0.7 * 3.0e8 + 5.0e8) + c["HCl"]) * cnvfac_t rtol = 1.0e-12
end

# ═════════════════════════════════════════════════════════════════════════════
# Task 3 — statechain metals (③) + GET_HPLUS Newton (④).  SCF:1281-1344
# (metals), SCF:1658-1876 (Newton), SCF:1890-3114 (the k/dk family),
# SCF:3129-3179 (CaCO3_PRECIP).  k-function expectations are MIRROR
# hand-transcriptions from those SCF lines carrying the GET_HPLUS-OWN
# constant set (Ks2 = 6.6e-8, Hso2 = 1.23, Tref 298 — deliberately NOT the
# AQCHEM_SO2 set in aq_chain.jl), the Newton oracle is the reference timeline's
# t=0 instance ([CHAIN] §5), and the assembly mirror pins the Kw/Kw_T split.
# ═════════════════════════════════════════════════════════════════════════════
using .GEOS_Chem_Het: statechain_metals, get_hplus          # Task 3: ③ + ④
using .GEOS_Chem_Het: kCO21, kCO22, kSO21, kSO22, kHNO3, kNH3, kHCl, kFA, kAA
using .GEOS_Chem_Het: dkCO21, dkCO22, dkSO21, dkSO22, dkHNO3, dkNH3, dkHCl,
    dkFA, dkAA, CaCO3_precip                               # the mirror's pieces

@testset "statechain metals (SCF:1281-1344)" begin
    AVO_T = 6.022140857e23           # PhysConstants AVO (common.jl)
    AIRMW_T = 28.9644                # AIRMW_GEOS (common.jl)
    MW_PFE_T = 55.85                 # pFe MW_g (species_database.yml)
    # day / night pair over one scenario; pFe rides chain_conc (ruling B)
    base = (; T = 298.0, NUMDEN = 2.46e19, CldFr = 0.05, QL = 1.0e-6)
    sc_day = HetScenario(; base..., SUNCOS = 0.5,
                         chain_conc = Dict("pFe" => 5.0e6))
    sc_night = HetScenario(; base..., SUNCOS = -0.3,
                           chain_conc = Dict("pFe" => 5.0e6))
    airden_t = 2.46e19 * 1.0e3 * AIRMW_T / AVO_T
    lwc_t    = max(0.0, 1.0e-6 * airden_t * 1.0e-3) / 0.05
    cnvfac_t = 1.0e3 * AIRMW_T / (airden_t * AVO_T)
    DUST = 2.0e3                                            # ng/m³ (②'s field)

    # —— mirror, SCF lines inline: Fe 3.5 % of dust (:1281), Mn = Fe/50
    #    (:1283), pFe [mcl/cm³→ng/m³] with AD/AIRVOL = AIRDEN (glue :329-331,
    #    SCF:1287-1290), Mn_ant = Fe_ant/10 (:1299 — the comment says 1/30,
    #    the CODE divides by 10), 50 % Mn dissolution MW 54.94 (:1311-1312),
    #    Fe 10 % ant / 1 % nat solubility via pFe's MW (:1319-1326), day
    #    10 % / night 90 % Fe(III) (:1332-1340), MnII = Mn_d (:1344)
    fe_nat = DUST * 35.0e-3
    mn_nat = fe_nat / 50.0
    fe_ant = 5.0e6 * cnvfac_t * 1.0e12 * airden_t / (AIRMW_T / MW_PFE_T)
    mn_ant = fe_ant / 10.0
    mn_d   = (mn_ant + mn_nat) * 1.0e-9 / 54.94 / lwc_t * 1.0e-3 * 0.5
    fe_d   = 0.1 * (fe_ant * 1.0e-9 / MW_PFE_T / lwc_t * 1.0e-3) +
             0.01 * (fe_nat * 1.0e-9 / MW_PFE_T / lwc_t * 1.0e-3)
    m_day   = statechain_metals(sc_day, DUST)
    m_night = statechain_metals(sc_night, DUST)
    @test m_day.MnII   ≈ mn_d      rtol = 1.0e-12   # [mol/L], SUNCOS-invariant
    @test m_night.MnII ≈ mn_d      rtol = 1.0e-12
    @test m_day.FeIII  ≈ 0.1 * fe_d rtol = 1.0e-12  # daytime branch :1335
    @test m_night.FeIII ≈ 0.9 * fe_d rtol = 1.0e-12 # nighttime branch :1339
    @test m_day.FeIII < m_night.FeIII               # the day/night swing (§3.4)

    # —— pFe absent (the Fortran ELSE :1293-1295): Fe_ant = 0, Mn_ant = 0 —
    #    natural dust alone survives
    sc_nopfe = HetScenario(; base..., SUNCOS = 0.5)
    m = statechain_metals(sc_nopfe, DUST)
    @test m.MnII ≈ mn_nat * 1.0e-9 / 54.94 / lwc_t * 1.0e-3 * 0.5 rtol = 1.0e-12
    @test m.FeIII ≈ 0.01 * (fe_nat * 1.0e-9 / MW_PFE_T / lwc_t * 1.0e-3) * 0.1 rtol = 1.0e-12

    # —— LWC = 0 (negative QL, the :1064 max(0,·)): the :1309/:1318 guards
    #    zero both metals
    sc_dry = HetScenario(; base..., SUNCOS = 0.5, QL = -1.0e-6)
    @test statechain_met(sc_dry).LWC == 0.0
    m0 = statechain_metals(sc_dry, DUST)
    @test m0.MnII == 0.0 && m0.FeIII == 0.0
end

@testset "GET_HPLUS k/dk family (SCF:1890-3114, own constant set)" begin
    # one state, two temperatures; every mirror is an independent hand
    # transcription from the SCF lines with the GET_HPLUS-OWN constants
    P, LWC, h = 0.9, 2.0e-6, 1.0e-5
    so2, cl, nh3 = 4.0e-10, 2.8e-11, 1.0e-9

    # kSO21 mirror (:2211-2220): Hso2 = 1.23/Dh 3.14e3, Ks1 = 1.3e-2/Dhr 1960,
    # Ks2 = 6.6e-8/Dhr 1500, exp(D·(1/T − 1/298)) — the ★ set that is NOT
    # aq_chain.jl's AQCHEM_SO2 set (Ks2 6.31e-8/B 5.05, HCSO2 1.22/10.55, Tref
    # 298.15); the ∉ pin makes the separation explicit
    kso21_m(P, T, LWC, h, so2) = begin
        Hso2_T = 1.23 * exp(3.14e3 * ((1 / T) - (1 / 298.0)))
        Ks1_T = 1.3e-2 * exp(1960.0 * ((1 / T) - (1 / 298.0)))
        Ks2_T = 6.6e-8 * exp(1500.0 * ((1 / T) - (1 / 298.0)))
        Hso2eff = Hso2_T * (1 + (Ks1_T / h) + ((Ks1_T * Ks2_T) / (h * h)))
        xSO2 = 1 / (1 + (Hso2eff * 0.08205 * T * LWC))
        Hso2_T * Ks1_T * so2 * P * xSO2 / h
    end
    kso21_kcldflavor(P, T, LWC, h, so2) = begin  # aq_chain.jl's _kcl_chain set
        tref = 298.15 / T - 1.0
        HCSO2 = 1.22 * exp(10.55 * tref)
        Ks1 = 1.30e-2 * exp(6.75 * tref)
        Ks2 = 6.31e-8 * exp(5.05 * tref)
        FH = HCSO2 * (1 + Ks1 / h + Ks1 * Ks2 / (h * h))
        HCSO2 * Ks1 * so2 * P / (1 + FH * 0.08205 * T * LWC) / h
    end
    # kSO22 mirror (:2351-2360) — the Ks2 = 6.6e-8 carrier
    kso22_m(P, T, LWC, h, so2) = begin
        Hso2_T = 1.23 * exp(3.14e3 * ((1 / T) - (1 / 298.0)))
        Ks1_T = 1.3e-2 * exp(1960.0 * ((1 / T) - (1 / 298.0)))
        Ks2_T = 6.6e-8 * exp(1500.0 * ((1 / T) - (1 / 298.0)))
        Hso2eff = Hso2_T * (1 + (Ks1_T / h) + ((Ks1_T * Ks2_T) / (h * h)))
        xSO2 = 1 / (1 + (Hso2eff * 0.08205 * T * LWC))
        Ks1_T * Ks2_T * Hso2_T / h / h * so2 * P * xSO2
    end
    # kHCl mirror (:2616-2624)
    khcl_m(P, T, LWC, h, cl) = begin
        Hcl_T = 1.5e3 * exp(2.3e3 * ((1 / T) - (1 / 298.0)))
        Kcl_T = 1.74e6 * exp(6900.0 * ((1 / T) - (1 / 298.0)))
        Hcleff = Hcl_T * (1 + (Kcl_T / h))
        xCl = 1 / (1 + (Hcleff * 0.08205 * T * LWC))
        Hcl_T * Kcl_T * cl * P * xCl / h
    end
    # kNH3 mirror (:2733-2741) — takes Kw as an ARGUMENT (SCF:2700)
    knh3_m(P, T, LWC, h, nh3, Kw_in) = begin
        Hnh3_T = 60.0 * exp(4200.0 * ((1 / T) - (1 / 298.0)))
        Ka1_T = 1.7e-5 * exp(-450.0 * ((1 / T) - (1 / 298.0)))
        Hnh3eff = Hnh3_T * (1 + ((Ka1_T * h) / Kw_in))
        xNH3 = 1 / (1 + (Hnh3eff * 0.08205 * T * LWC))
        h * Hnh3_T * Ka1_T * nh3 * P * xNH3 / Kw_in
    end
    # dkNH3 mirror (:2804-2812)
    dknh3_m(P, T, LWC, h, nh3, Kw_in) = begin
        Hnh3_T = 60.0 * exp(4200.0 * ((1 / T) - (1 / 298.0)))
        Ka1_T = 1.7e-5 * exp(-450.0 * ((1 / T) - (1 / 298.0)))
        Ka1_T * Hnh3_T * nh3 * Kw_in * P * (1 + Hnh3_T * 0.08205 * T * LWC) /
        (Hnh3_T * 0.08205 * T * LWC * (Kw_in + Ka1_T * h) + Kw_in)^2
    end
    # CaCO3_PRECIP mirror (:3167-3177)
    caco3_m(P, T, h) = begin
        Hco2_T = 3.4e-2 * exp(2.44e3 * ((1 / T) - (1 / 298.0)))
        Kc1_T = 4.3e-7 * exp(-1000.0 * ((1 / T) - (1 / 298.0)))
        Kc2_T = 4.68e-11 * exp(-1760.0 * ((1 / T) - (1 / 298.0)))
        Ksp_T = 3.3e-9 * exp(-1200.0 * ((1 / T) - (1 / 298.0)))
        (Ksp_T * h * h / (Kc1_T * Kc2_T * Hco2_T * 390.0e-6 * P),
         2 * Ksp_T * h / (Kc1_T * Kc2_T * Hco2_T * 390.0e-6 * P))
    end
    for T in (298.0, 273.0)
        @test kSO21(P, T, LWC, h, so2) ≈ kso21_m(P, T, LWC, h, so2) rtol = 1.0e-12
        @test kSO22(P, T, LWC, h, so2) ≈ kso22_m(P, T, LWC, h, so2) rtol = 1.0e-12
        @test kHCl(P, T, LWC, h, cl) ≈ khcl_m(P, T, LWC, h, cl) rtol = 1.0e-12
        @test kNH3(P, T, LWC, h, nh3, 1.0e-14) ≈
              knh3_m(P, T, LWC, h, nh3, 1.0e-14) rtol = 1.0e-12
        @test dkNH3(P, T, LWC, h, nh3, 1.0e-14) ≈
              dknh3_m(P, T, LWC, h, nh3, 1.0e-14) rtol = 1.0e-12
        fca, dca = CaCO3_precip(P, T, h)
        fm, dm = caco3_m(P, T, h)
        @test fca ≈ fm rtol = 1.0e-12
        @test dca ≈ dm rtol = 1.0e-12
    end
    # ★ the two-set pin at T ≠ 298: the module value matches the GET_HPLUS
    #    mirror and does NOT match the kcld-flavored transcription
    @test kSO21(P, 273.0, LWC, h, so2) ≉ kso21_kcldflavor(P, 273.0, LWC, h, so2)
    @test kSO22(P, 273.0, LWC, h, so2) ≉
          begin
              tref = 298.15 / 273.0 - 1.0
              Ks1 = 1.30e-2 * exp(6.75 * tref); Ks2 = 6.31e-8 * exp(5.05 * tref)
              FH = 1.22 * exp(10.55 * tref) * (1 + Ks1 / h + Ks1 * Ks2 / (h * h))
              Ks1 * Ks2 * 1.22 * exp(10.55 * tref) / h / h * so2 * P /
              (1 + FH * 0.08205 * 273.0 * LWC)
          end
    # kNH3 is Kw-argument-driven (the split's callee side)
    kw_t = 1.0e-14 * exp(-6710.0 * ((1 / 273.0) - (1 / 298.0)))
    @test kw_t != 1.0e-14                       # the two constants differ
    @test kNH3(P, 273.0, LWC, h, nh3, kw_t) != kNH3(P, 273.0, LWC, h, nh3, 1.0e-14)
    @test kNH3(P, 273.0, LWC, h, nh3, kw_t) ≈ knh3_m(P, 273.0, LWC, h, nh3, kw_t) rtol = 1.0e-12
end

@testset "GET_HPLUS Newton (SCF:1658-1876)" begin
    AVO_T = 6.022140857e23
    AIRMW_T = 28.9644
    zero_ions() = (SO4nss = 0.0, HMSc = 0.0, TNH3 = 0.0, CL = 0.0, TNA = 0.0,
                   DUST = 0.0, TDCA = 0.0, TNO3 = 0.0, TFA = 0.0, TAA = 0.0)

    # —— the t=0 oracle ([CHAIN] §5): reference timeline numden, the pin-6
    #    SALACL/SALCCL = 4e8 educt pins, and the t=0 seeds SO2/HNO3/HCOOH
    #    (het_1480_phase2/box_states.csv row 0); everything else 0 (no dust
    #    IC → metals exactly 0).  The real-Fortran chain's root here is
    #    pH 3.0406 — h ≈ 9.11e-4 back-computed from the frozen K_CLD(5);
    #    the doc's "1e-3/pH 3.0406" is a rounded label
    numden_o = 2.4627323169656582e19
    sc_o = HetScenario(T = 298.0, NUMDEN = numden_o, CldFr = 0.05, QL = 1.0e-6,
                       educt_conc = Dict("SALACL" => 4.0e8, "SALCCL" => 4.0e8))
    c0 = Dict("SO2" => 9.850929e9, "HNO3" => 1.231366e10, "HCOOH" => 4.925465e9)
    met_o = statechain_met(sc_o)
    ions_o = statechain_ions(sc_o, c0, met_o.LWC)
    m_o = statechain_metals(sc_o, ions_o.DUST)
    @test m_o.MnII == 0.0 && m_o.FeIII == 0.0      # DUST = 0 at t=0
    cnvfac_o = 1.0e3 * AIRMW_T /
               ((numden_o * 1.0e3 * AIRMW_T / AVO_T) * AVO_T)
    h_o = get_hplus(met_o.P_atm, sc_o.T, met_o.LWC, ions_o;
                    SO2 = c0["SO2"] * cnvfac_o)    # SO2_AfterSS = SO2·CNVFAC (:1026)
    @test abs(h_o - 9.11e-4) / 9.11e-4 <= 3.0e-2   # the ±3 % sanity anchor

    # —— clamp interiors: all-zero ions converge inside (pH, the CO2/water
    #    root); strongly alkaline hits the 1e-14 floor; acidic respects the
    #    1e-1 cap (the clamp is pH ∈ [1,14], SCF:1843/1846)
    h0 = get_hplus(1.0, 298.0, 1.0e-6, zero_ions())
    @test isfinite(h0) && 1.0e-14 < h0 < 1.0e-1
    @test h0 ≈ 2.3897e-6 rtol = 1.0e-3             # ≈ pH 5.6 (water + CO2)
    halk = get_hplus(1.0, 298.0, 1.0e-6, merge(zero_ions(), (TNA = 1.0e2,)))
    @test halk ≈ 1.0e-14 rtol = 1.0e-9             # the pH-14 floor
    hacid = get_hplus(1.0, 298.0, 1.0e-6, merge(zero_ions(), (SO4nss = 1.0,)))
    @test hacid ≈ 1.0e-1 rtol = 1.0e-9             # the pH-1 cap

    # —— the assembly mirror: hand-written SCF:1742-1874 wiring over the
    #    module's (independently pinned) k/dk functions.  ★ the Kw / Kw_T
    #    split — f's own ±Kw/nHPLUS term uses the BASE Kw (:1816/:1821,
    #    :1830/:1834) while kNH3/dkNH3 receive Kw_T = Kw·exp(DhrKw·(1/T −
    #    1/298)) (:1750, :1779/:1799); passing base Kw into kNH3 instead
    #    moves the T = 273 root by 3×, using Kw_T in f by 3e-4 — both wrong
    #    splits fail the rtol = 1e-12 mirror gate
    function mirror_newton(P, T, LWC, nt; SO2 = 0.0, kw_f = 1.0e-14,
                           kw_nh3 = 1.0e-14 * exp(-6710.0 * ((1 / T) - (1 / 298.0))))
        ipH = -log10(3.16227766016837953e-5)
        newpH = 0.0
        count = 0
        while abs(ipH - newpH) > 0.01
            count += 1
            if count != 1
                ipH = newpH
            end
            nHPLUS = 10.0^(-ipH)
            fHCO3 = kCO21(P, T, LWC, nHPLUS); fCO3 = kCO22(P, T, LWC, nHPLUS)
            fHSO3 = kSO21(P, T, LWC, nHPLUS, SO2)
            fSO3 = kSO22(P, T, LWC, nHPLUS, SO2)
            fHNO3 = kHNO3(P, T, LWC, nHPLUS, nt.TNO3)
            fNH4 = kNH3(P, T, LWC, nHPLUS, nt.TNH3, kw_nh3)
            fHCl = kHCl(P, T, LWC, nHPLUS, nt.CL)
            fFA = kFA(P, T, LWC, nHPLUS, nt.TFA)
            fAA = kAA(P, T, LWC, nHPLUS, nt.TAA)
            dHCO3 = dkCO21(P, T, LWC, nHPLUS); dCO3 = dkCO22(P, T, LWC, nHPLUS)
            dHSO3 = dkSO21(P, T, LWC, nHPLUS, SO2)
            dSO3 = dkSO22(P, T, LWC, nHPLUS, SO2)
            dHNO3 = dkHNO3(P, T, LWC, nHPLUS, nt.TNO3)
            dNH4 = dkNH3(P, T, LWC, nHPLUS, nt.TNH3, kw_nh3)
            dHCl = dkHCl(P, T, LWC, nHPLUS, nt.CL)
            dFA = dkFA(P, T, LWC, nHPLUS, nt.TFA)
            dAA = dkAA(P, T, LWC, nHPLUS, nt.TAA)
            fCa, dCa = CaCO3_precip(P, T, nHPLUS)
            if fCa >= nt.TDCA      # branch 1: all Ca dissolved (:1811)
                D = (2 * nt.SO4nss) - (nt.TNA + 2 * nt.TDCA)
                f = D - nHPLUS + kw_f / nHPLUS + fHCO3 + 2 * fCO3 + fHSO3 +
                    2 * fSO3 + fHNO3 - fNH4 + fHCl + fFA + fAA
                df = -1.0 - kw_f / nHPLUS / nHPLUS + dHCO3 + 2 * dCO3 + dHSO3 +
                     2 * dSO3 + dHNO3 - dNH4 + dHCl + dFA + dAA
            else                   # branch 2: CaCO3 precipitated (:1825)
                D = (2 * nt.SO4nss) - nt.TNA
                f = D - nHPLUS + kw_f / nHPLUS + fHCO3 + 2 * fCO3 + fHSO3 +
                    2 * fSO3 + fHNO3 - fNH4 + fHCl + fFA + fAA - 2 * fCa
                df = -1.0 - kw_f / nHPLUS / nHPLUS + dHCO3 + 2 * dCO3 + dHSO3 +
                     2 * dSO3 + dHNO3 - dNH4 + dHCl + dFA + dAA - 2 * dCa
            end
            nnHPLUS = nHPLUS - f / df
            nnHPLUS = max(nnHPLUS, 1.0e-14)
            nnHPLUS = min(nnHPLUS, 1.0e-1)
            if count > 50           # :1850: average of the last two pH
                newpH = ((-log10(nnHPLUS)) + (-log10(nHPLUS))) / 2.0
                break
            else
                newpH = -log10(nnHPLUS)
            end
        end
        return 10.0^(-newpH)
    end

    # branch-1 state (fCa ≫ TDCA) at T = 273, TNH3-heavy so the split bites
    nt1 = (SO4nss = 1.0e-4, HMSc = 0.0, TNH3 = 1.0e-8, CL = 1.0e-11,
           TNA = 1.0e-5, DUST = 0.0, TDCA = 1.0e-6, TNO3 = 1.0e-9,
           TFA = 1.0e-10, TAA = 1.0e-10)
    h1 = get_hplus(1.0, 273.0, 1.0e-6, nt1; SO2 = 1.0e-9)
    @test h1 ≈ mirror_newton(1.0, 273.0, 1.0e-6, nt1; SO2 = 1.0e-9) rtol = 1.0e-12
    @test h1 ≉ mirror_newton(1.0, 273.0, 1.0e-6, nt1; SO2 = 1.0e-9,
                             kw_nh3 = 1.0e-14)      # wrong split: base Kw into kNH3
    @test h1 ≉ mirror_newton(1.0, 273.0, 1.0e-6, nt1; SO2 = 1.0e-9,
                             kw_f = 1.0e-14 * exp(-6710.0 * ((1 / 273.0) - (1 / 298.0))))
                                                    # wrong split: Kw_T into f
    # branch-2 state (alkaline + TDCA: fCa < TDCA, the precip branch)
    nt2 = merge(zero_ions(), (TDCA = 1.0,))
    h2 = get_hplus(1.0, 298.0, 1.0e-6, nt2)
    @test h2 ≈ mirror_newton(1.0, 298.0, 1.0e-6, nt2) rtol = 1.0e-12
    @test h2 < 1.0e-8                              # alkaline root, Ca term active
    # and the oracle root equals its own assembly mirror (bit-level ops)
    @test h_o ≈ mirror_newton(met_o.P_atm, sc_o.T, met_o.LWC, ions_o;
                              SO2 = c0["SO2"] * cnvfac_o) rtol = 1.0e-12
end

# ═════════════════════════════════════════════════════════════════════════════
# Task 4 — statechain(sc, c): the composition capstone (①→②→③→④ behind the
# SET_SO2 entry gate; KaqHMS/KaqHMS2 derived UNCONDITIONALLY — their Fortran
# home is SetHetState's AEROSOL channel, fullchem_HetStateFuncs.F90:717-731,
# outside the gate) + the L2 t=0 oracle: the six K_CLD rates recomputed from
# the STATE-DERIVED scenario must reproduce the real-Fortran archive
# (kpp_reference_box/output/host_t0_rates.csv — the instance
# tests/test_host_t0_parity.py freezes).  The crown-jewel gate: every chain
# segment composes into geos_chem_het_k within tolerance.
# ═════════════════════════════════════════════════════════════════════════════

@testset "statechain L2 t=0 oracle" begin
    # —— the oracle instance: driver prescribed_scenario() fields inlined
    #    verbatim (drivers/het_box.jl — NOT included here; T0/P0/R_GAS are
    #    the driver's top consts), with NUMDEN exactly as the driver's
    #    two-step expression computes it — bit-identical to the reference
    #    timeline's t=0 numden 2.4627323169656582e19 (Task-2 ruling: the
    #    oracle anchors ride the timeline value).  QL keeps its default
    #    1e-6 = the timeline's aLiq; the educt_conc SALACL/SALCCL = 4e8
    #    are the pin-6 educt pins; LWC/phCloud/MnII/FeIII/P_atm are the
    #    PRESCRIBED base values statechain overrides gate-on (gate-off:
    #    phCloud/MnII/FeIII keep base, LWC carries the ①-derived value);
    #    KaqHMS/KaqHMS2 default 0 — derived in both branches.
    T0 = 298.0; P0 = 101325.0; R_GAS = 8.31446
    C_AIR = P0 / (R_GAS * T0)
    sc = HetScenario(;
        T = T0,
        NUMDEN = C_AIR * 6.022140857e23 / 1.0e6,   # molec/cm³
        RELHUM = 60.0,
        SUNCOS = 0.5,
        stratBox = false,
        natSurface = false,
        CldFr = 0.05, ClearFr = 0.95,
        xArea = [1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7,
                 2.0e-7, 1.0e-7, 5.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7],
        xRadi = fill(0.8e-5, 14),
        aClArea = 1.0e-7, aClRadi = 1.0e-4, aClVol = 2.0e-11,
        AWATER_FINE = 10.0, AWATER_COARSE = 2.0,
        KHETI_SLA = [1.0e-4, 5.0e-5, 4.0e-4, 2.0e-4, 6.0e-4, 3.0e-5,
                     7.0e-5, 8.0e-5, 9.0e-5, 1.05e-4, 1.1e-4],
        f_Acid_SSA = 0.5, f_Acid_SSC = 0.5,
        H_PLUS = 1.0e-4,
        SO4_molal = 1.0e-3, NO3_molal = 1.0e-3, HSO4_molal = 1.0e-4,
        Cl_conc_SSA = 5.5, Cl_conc_SSC = 5.5, Cl_conc_Cld = 2.0e-3,
        Br_conc_SSA = 0.02, Br_conc_SSC = 0.01, Br_conc_Cld = 8.0e-4,
        phCloud = 1.0e-4, phSSA1 = 2.0e-4, phSSA2 = 3.0e-4,
        H_conc_lCl = 5.0e-5, H_conc_SSA = 2.0e-4, H_conc_SSC = 1.0e-3,
        HSO3_aq = 3.0e-6, SO3_aq = 5.0e-8, TSO3_aq = 1.0e-5,
        HSO3m = 0.7, SO3mm = 0.2,
        Br_over_Cl_Cld = 2.0e-3, Br_over_Cl_SSA = 4.0e-4,
        Br_over_Cl_SSC = 2.0e-3,
        frac_Cl_CldA = 0.35, frac_Cl_CldC = 0.25, frac_Cl_CldG = 0.40,
        frac_Br_CldA = 0.45, frac_Br_CldC = 0.30, frac_Br_CldG = 0.25,
        frac_SALACL = 0.6, frac_HSO3_aq = 0.8, frac_SO3_aq = 0.3,
        HCl_theta = 0.9, HBr_theta = 0.05, HNO3_theta = 0.4,
        educt_conc = Dict(
            "H2O"    => 2.95e17,
            "SALACL" => 4.0e8, "SALCCL" => 4.0e8,
            "HCl"    => 2.5e9, "HBr"    => 2.5e7,
            "BrSALA" => 1.0e7, "BrSALC" => 1.0e7,
            "SALAAL" => 4.0e8, "SALCAL" => 1.0e9,
        ),
        LWC = 3.0e-7, P_atm = 1.0,
        MnII = 1.0e-6, FeIII = 5.0e-6,
    )
    # —— the t=0 state: EXACT ic_het_kpp.csv literals.  The brief's template
    #    0.4e-9·NUMDEN sits 1.6e-8 rel OFF the seeded IC (the seeding
    #    pipeline's own numden path) and row 6's ÷[SO2] gate is 1e-12, so
    #    the exact seeded values are required.  Every other chain species
    #    reads 0 (HCl/SO4/SO4s/HMS/NIT/NITs/ACTA = 0; NH3 absent; no dust
    #    IC → DUST = 0 → metals exactly 0 — SUNCOS is moot here)
    c0 = Dict("SO2"   => 9.850929109191465e9,
              "HNO3"  => 1.231366138648933e10,
              "HCOOH" => 4.925464554595731e9)
    scp = statechain(sc, c0)
    # —— the L2 oracle: rows 1-5 gate 1e-5 (h = the Newton root carries the
    #     iterate-level agreement; 1e-5 absorbs cross-libm ulps); row 6 is
    #     h-free — inputs T, FC, [SO2] only — and gates 1e-12
    kfort = (9.9066505313894029e-17, 9.1133642292157060e-23, 0.0,
             1.3080146890718427e-22, 1.3575177782877995e-09,
             9.3915471537104365e-23)
    rows = ntuple(i -> GEOS_Chem_KCld("K_CLD", i), 6)
    for i in 1:5
        if kfort[i] == 0.0
            # row 3, the metal-catalyzed path: DUST = 0 → metcat = 0 → the
            # row is EXACTLY 0 both sides; the template's ratio form would
            # be 0/0 = NaN, so pin the zero directly
            @test geos_chem_het_k(rows[i], scp, c0) == 0.0
        else
            @test abs(geos_chem_het_k(rows[i], scp, c0) / kfort[i] - 1) <= 1.0e-5
        end
    end
    @test abs(geos_chem_het_k(rows[6], scp, c0) / kfort[6] - 1) <= 1.0e-12
    @test abs(scp.LWC - 2.3698e-8) / 2.3698e-8 <= 1.0e-3
    # —— KaqHMS/KaqHMS2 vs the archive's kaqhms/kaqhms2 columns (the real
    #    chain's own SetHetState AEROSOL-channel values at this T)
    @test scp.KaqHMS  ≈ 3.5325064835171684e-11 rtol = 1.0e-9
    @test scp.KaqHMS2 ≈ 1.0733196574215590e-25 rtol = 1.0e-9
    # ★ KNOWN DISAGREEMENT with the driver's so2mp_scenario() literals
    #   (KaqHMS = 3.6e-7, KaqHMS2 = 1.08e-21 — a factor 1.02e4 ABOVE these),
    #   deliberately NOT tuned away: the driver literals assume
    #   AteAeropH = pH 4 (Hplus_a = H_PLUS = 1e-4), but the KPP box closure
    #   NEVER fills AteAeropH, so the real chain ran at pH_a = 0 → h_a = 1
    #   mol/L (spec §6.5 ruling a).  Archive parity above is the binding
    #   contract; real aerosol pH is Gap 4 — see task-4-report.md
    # —— gate-off: QL = 0 → derived LWC = 0 → the SET_SO2 entry gate closes
    #    (SCF:1081-1085 early return): phCloud = 0.0 — SCF's UNCONDITIONAL
    #    entry zeroing (:1006-1007), NOT previous-tick persistence (the
    #    pre-⑤b reading, falsified by the K dump's pHCloud = 0 at the
    #    gate-off hours); H_conc_lCl = 10⁰ = 1 on it; MnII/FeIII keep base
    #    (their genuine persistence — the zeroing list spares them), but
    #    LWC carries the ①-derived value — ≤1e-20 closes _kcl_chain's
    #    consumer gate → the six K_CLD rows are structurally zero, faithful
    #    to the Fortran's unconditional entry zeroing (SCF:1006-1034);
    #    KaqHMS still derived (outside the gate)
    sc0 = with_overrides(sc; QL = 0.0)
    sc0p = statechain(sc0, c0)
    @test sc0p.phCloud == 0.0 && sc0p.H_conc_lCl == 1.0
    @test sc0p.MnII == sc0.MnII && sc0p.FeIII == sc0.FeIII
    @test sc0p.LWC == statechain_met(sc0).LWC          # the ①-derived value
    @test sc0p.LWC <= 1.0e-20                          # consumer gate closed
    for i in 1:6                                       # structural zero
        @test geos_chem_het_k(rows[i], sc0p, c0) == 0.0
    end
    # —— fix ① (2026-11-04): the K_MDL gate reads the DERIVED scenario
    #    members (the statechain frame — `_set_so2_open` sees phCloud = 0 +
    #    LWC ≤ 1e-20 on sc0p, the solved phCloud > 0 on scp).  The form is
    #    positive at both states (c0 carries no MDL/CH2O → S24 ratio 0),
    #    so these pin the gate, not the form's own guards
    @test geos_chem_het_k(GEOS_Chem_CloudMDL("K_MDL"), sc0p, c0) == 0.0
    @test scp.phCloud > 0.0
    @test geos_chem_het_k(GEOS_Chem_CloudMDL("K_MDL"), scp, c0) > 0.0
    @test sc0p.KaqHMS == scp.KaqHMS && sc0p.KaqHMS2 == scp.KaqHMS2
    # ⑤c gate-off arm: the SCF:1010-1011 entry pair (SafeDiv on it → the
    # fracs are EXACTLY 0.5), and the molar-ratio members 0 via LWC = 0
    @test sc0p.HSO3_aq == 1.0e-32 && sc0p.SO3_aq == 1.0e-32
    @test sc0p.TSO3_aq == 2.0e-32
    @test sc0p.frac_HSO3_aq == 0.5 && sc0p.frac_SO3_aq == 0.5
    @test sc0p.HSO3m == 0.0 && sc0p.SO3mm == 0.0
end

# —— T1-m3 carry-forward: the (t, c) arity end-to-end — the c dict the layer
#    hands a 2-arg scenario IS the u0-folded dict the row fns see ————————
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
using .BoxCore                                # load_and_lower (the K_CLD fixture)
@testset "geos_chem_het_layer: (t, c) scenario sees the row-fn c dict" begin
    fx = joinpath(@__DIR__, "..", "fixtures", "het_k_cld_fixture.yaml")
    lb = load_and_lower(fx; rate_handlers = geos_chem_het_handlers(),
                        photo_type = Int,           # no photo rows in fixture
                        het_type = GEOS_Chem_KCld)
    captured = Ref{Union{Nothing,Dict{String,Float64}}}(nothing)
    lay = geos_chem_het_layer(lb;
        scenario = (t, c) -> (captured[] = c; HetScenario()))
    u0 = Dict{String,Float64}(String(sp.name) => Float64(i)
                              for (i, sp) in enumerate(lb.mech.species))
    lay.init(u0)                                    # the t=0 application
    cspecies = geos_chem_het_c_species(lb.hets)
    expected = Dict{String,Float64}(nm => u0[nm] * GEOS_Chem_Het.ODE_X
                                    for nm in cspecies if haskey(u0, nm))
    @test captured[] == expected                    # same dict, bit-identical
    @test "SO2" in keys(captured[])                 # the K_CLD chain's read
end

# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑤ — statechain_halides ("gap3 for halides", 2026-11-03).  HSF =
# fullchem_HetStateFuncs.F90 (14.8.0): Get_Halide_SsaConc :1155-1199, the
# f_Alk/gate block :216-231, Halide_Conc :996-1053, Get_Theta_Ice :842-884.
# Expected values are MIRROR recomputations from the same HSF lines plus the
# pinned-state dump's t=0 oracle facts (docs/het_statehet_frozen_inputs.md):
# SSC_is_Acid = true from t=0 (SALC ≡ 0), H_conc_SSA = 1.0 / H_conc_SSC = 1e-5
# / phSSA1 = phSSA2 = 0 (the AteAeropH artifact family).
# ═════════════════════════════════════════════════════════════════════════════
using .GEOS_Chem_Het: statechain_halides, _ssa_conc   # ⑤ (module-internal)
using .GEOS_Chem_Het: statechain_cld, _l2g_halide      # ⑤b (module-internal)
@testset "statechain_halides: _ssa_conc (HSF:1155-1199)" begin
    AVO_T = 6.022140857e23
    # formula mirror: V_tot = (A·r/3)·1e-3 [L/cm³], conc = (n/AVO)/V_tot
    V = (1.0e-7 * 8.0e-6 / 3.0) * 1.0e-3
    @test _ssa_conc(1.0e8, 1.0e-7, 8.0e-6) ≈ (1.0e8 / AVO_T) / V rtol = 1e-13 atol = 0.0
    # out-of-cloud skip: V_tot = (1e-12·1e-8/3)·1e-3 = 3.3e-24 ≤ 1e-20 → 0
    @test _ssa_conc(1.0e8, 1.0e-12, 1.0e-8) == 0.0
    # the MAX(conc, 0) clamp on negative n_x
    @test _ssa_conc(-1.0e8, 1.0e-7, 8.0e-6) == 0.0
end

@testset "statechain_halides: box-artifact gates + composition (HSF:216-231/:209-216)" begin
    AVO_T = 6.022140857e23
    # the dump's regime: chain-only SALA/SALC absent (box glue never fills
    # them) → f_Alk = SafeDiv alt 0 → ACID from t=0, both families
    sc = HetScenario(; T = 298.0, aClArea = 3.0e-8, aClRadi = 1.2e-5,
                     xArea = vcat(fill(1.0e-8, 11), [1.0e-7], fill(1.0e-8, 2)),
                     xRadi = vcat(fill(1.0e-5, 11), [8.0e-6], fill(1.0e-5, 2)),
                     educt_conc = Dict("SALAAL" => 1.38e-1, "SALCAL" => 1.0e-2,
                                       "BrSALA" => 1.0e8, "BrSALC" => 1.0e7,
                                       "SALACL" => 1.0e9, "SALCCL" => 1.0e8))
    c = Dict("HNO3" => 2.5e9, "HCl" => 2.5e9, "HBr" => 2.5e7,
             "NIT" => 1.5e9, "SO4" => 1.0e9)
    hal = statechain_halides(sc, c)

    # — gates: SALA/SALC ≡ 0 → acid (the 70×/24× hour-1 dump pin) —————
    @test hal.f_Alk_SSA == 0.0 && hal.f_Alk_SSC == 0.0
    @test hal.SSA_is_Acid && hal.SSC_is_Acid
    @test !hal.SSA_is_Alk && !hal.SSC_is_Alk
    @test hal.f_Acid_SSA == 1.0 && hal.f_Acid_SSC == 1.0
    # — the AteAeropH artifact family ————————————————————————————————
    @test hal.H_conc_SSA == 1.0                # 10^0 (never-filled AteAeropH)
    @test hal.H_conc_SSC == 1.0e-5             # hardcoded (HSF:216)
    @test hal.phSSA1 == 0.0 && hal.phSSA2 == 0.0   # Gam_ClNO2 H⁺ slot

    # — composition mirrors: ACL geometry fine, surface bin 12 coarse ————
    V_acl = (3.0e-8 * 1.2e-5 / 3.0) * 1.0e-3
    V_ssc = (1.0e-7 * 8.0e-6 / 3.0) * 1.0e-3
    @test hal.Br_conc_SSA ≈ (1.0e8 / AVO_T) / V_acl rtol = 1e-13 atol = 0.0
    @test hal.Br_conc_SSC ≈ (1.0e7 / AVO_T) / V_ssc rtol = 1e-13 atol = 0.0
    @test hal.Cl_conc_SSA ≈ (1.0e9 / AVO_T) / V_acl rtol = 1e-13 atol = 0.0
    @test hal.Cl_conc_SSC ≈ (1.0e8 / AVO_T) / V_ssc rtol = 1e-13 atol = 0.0
    @test hal.Br_over_Cl_SSA ≈ hal.Br_conc_SSA / hal.Cl_conc_SSA rtol = 1e-13 atol = 0.0
    @test hal.Br_over_Cl_SSC ≈ hal.Br_conc_SSC / hal.Cl_conc_SSC rtol = 1e-13 atol = 0.0
    # frac_SALACL = SALACL / (SALACL + NIT + SO4)   (HSF:1047-1053)
    @test hal.frac_SALACL ≈ 1.0e9 / (1.0e9 + 1.5e9 + 1.0e9) rtol = 1e-13 atol = 0.0

    # — thetas, Get_Theta_Ice mirror (HSF:869-884) at T = 298 ——————————
    K1 = (7.5e-5 * exp(4585.0 / 298.0)) / 2.7e14
    K2 = (1.3e-5 * exp(4600.0 / 298.0)) / 3.0e14
    den = 1.0 + K1 * 2.5e9 + K2 * 2.5e9
    @test hal.HNO3_theta ≈ K1 * 2.5e9 / den rtol = 1e-13 atol = 0.0
    @test hal.HCl_theta  ≈ K2 * 2.5e9 / den rtol = 1e-13 atol = 0.0
    @test hal.HBr_theta  ≈ min(4.14e-10 * 2.5e7^0.88, 1.0) rtol = 1e-13 atol = 0.0
    @test hal.HBr_theta < 1.0                     # the cap is not binding here
end

@testset "statechain_halides: alkaline branch + clamps (HSF:216-231)" begin
    # SALC mass tracer PRESENT → the gate can go alkaline: f_Alk = 0.5
    sc = HetScenario(; T = 298.0,
                     chain_conc = Dict("SALA" => 1.0e9, "SALC" => 4.0e9),
                     educt_conc = Dict("SALAAL" => 5.0e8, "SALCAL" => 2.0e9))
    hal = statechain_halides(sc, Dict{String,Float64}())
    @test hal.f_Alk_SSA == 0.5                       # 5e8/1e9
    @test hal.f_Alk_SSC == 0.5                       # 2e9/4e9
    @test hal.SSA_is_Alk && hal.SSC_is_Alk           # |0.5| > 0.01
    @test !hal.SSA_is_Acid && !hal.SSC_is_Acid
    @test hal.f_Acid_SSA == 0.5
    # the 0.01 knife edge: f_Alk = 0.01 exactly → acid (|f| > 0.01 is false)
    sc2 = HetScenario(; T = 298.0,
                      chain_conc = Dict("SALA" => 1.0e10),
                      educt_conc = Dict("SALAAL" => 1.0e8))
    @test statechain_halides(sc2, Dict{String,Float64}()).SSA_is_Acid
    # clamp: SALAAL > SALA → f_Alk capped at 1 (MAX(MIN(·,1),0))
    sc3 = HetScenario(; T = 298.0,
                      chain_conc = Dict("SALA" => 1.0e9),
                      educt_conc = Dict("SALAAL" => 2.5e9))
    @test statechain_halides(sc3, Dict{String,Float64}()).f_Alk_SSA == 1.0
    # state wins over prescribed: c's BrSALC overrides educt_conc (deplete)
    sc4 = HetScenario(; T = 298.0,
                      educt_conc = Dict("BrSALC" => 1.0e7))
    h4 = statechain_halides(sc4, Dict("BrSALC" => 3.0e5))
    @test h4.Br_conc_SSC ≈ (3.0e5 / 6.022140857e23) / ((1.0e-8 * 1.0e-5 / 3.0) * 1.0e-3) rtol = 1e-13 atol = 0.0
end

@testset "statechain capstone carries ⑤ + ⑤b in BOTH branches" begin
    # gate ON (cloudy + SO2): halide + cloud overrides ride along; phCloud
    # is a pH VALUE (⑤b), H_conc_lCl = 10^(-pH) (HSF:213 form)
    sc = HetScenario(; T = 298.0, NUMDEN = 2.46e19, CldFr = 0.05, QL = 1.0e-6,
                     educt_conc = Dict("SALACL" => 1.0e9, "SALCCL" => 1.0e8,
                                       "BrSALA" => 1.0e8, "BrSALC" => 1.0e7,
                                       "SALAAL" => 0.138, "SALCAL" => 1.0e-2),
                     H_conc_lCl = 5.0e-5, aLiq = 1.0e-6)  # frozen literals, must NOT survive
    c = Dict("SO2" => 8.0e9, "HNO3" => 2.5e9, "HCl" => 2.5e9, "HBr" => 2.5e7,
             "NIT" => 1.5e9, "SO4" => 1.0e9)
    scp = statechain(sc, c)
    @test scp.SSC_is_Acid                         # the 70× hour-1 fix, live now
    @test scp.H_conc_SSA == 1.0 && scp.H_conc_SSC == 1.0e-5
    @test scp.H_conc_lCl == 10.0^(-scp.phCloud)   # pH-value member (HSF:213)
    @test scp.phCloud > 0.0 && scp.phCloud < 7.0  # the Newton pH, physical range
    @test scp.Br_over_Cl_SSA != 4.0e-4            # derived, not the frozen literal
    # ⑤b gate-on: cloud geometry DERIVED (Cld_Params mirror at this state)
    ad = 2.46e19 * 1.0e3 * 28.9644 / 6.022140857e23       # AD [kg/m³ ≡ g/L]
    vliq = 1.0e-6 * ad / 1.0e-3 / 1.0e6                   # VLiq [cm³]
    @test scp.aLiq ≈ 3.0 * vliq / 1.0e-3 rtol = 1e-13 atol = 0.0
    @test scp.aLiq != 1.0e-6                     # derived, not the frozen literal
    @test scp.aIce > 0.0 && scp.rIce > 0.0       # Heymsfield branch T ≥ 217
    @test scp.Br_conc_Cld > 0.0 && scp.Cl_conc_Cld > 0.0
    @test scp.Br_over_Cl_Cld > 0.0
    # ⑤c rides along (fix ③): the S(IV) members derive gate-on — a valid
    # fraction pair, never the placeholder literals (0.8/0.3/3e-6)
    @test scp.frac_HSO3_aq + scp.frac_SO3_aq ≈ 1.0 rtol = 1e-12 atol = 0.0
    @test scp.frac_HSO3_aq != 0.8 && scp.HSO3_aq != 3.0e-6
    # gate OFF (dry, QL = 0 → QI = 1e-7 still > 0: NOT the no-cloud exit):
    # ⑤/⑤b still apply (HSF:790/:800/:803 all outside SET_SO2); phCloud
    # = 0.0 by SCF:1006 UNCONDITIONAL entry zeroing (falsified the old
    # previous-tick-persistence reading — the K dump shows pHCloud = 0 at
    # gate-off hours), H_conc_lCl = 10⁰ = 1 on it
    sc0 = with_overrides(sc; QL = 0.0)
    sc0p = statechain(sc0, c)
    @test sc0p.SSC_is_Acid
    @test sc0p.H_conc_SSA == 1.0
    @test sc0p.phCloud == 0.0                     # entry-zeroed, not persisted
    @test sc0p.H_conc_lCl == 1.0                  # 10⁰ on the zeroed member
    @test sc0p.aLiq == 0.0 && sc0p.rLiq == 1.0e-3 # VLiq = 0 (not the exit form)
    @test sc0p.aIce > 0.0                         # VIce still derived (QI > 0)
    @test sc0p.Br_conc_Cld == 0.0 && sc0p.Cl_conc_Cld == 0.0  # V_tot < 1e-20
    # gate OFF with cloud still present (no SO2): ⑤b runs at pH = 0 — the
    # dissociation boost is OFF (★pH > 0 gate, henry :90-91) but the
    # partitioning itself still computes → strictly less Br⁻ than the
    # boosted gate-on value
    c1 = Dict("HNO3" => 2.5e9, "HCl" => 2.5e9, "HBr" => 2.5e7,
              "NIT" => 1.5e9, "SO4" => 1.0e9)
    sc1p = statechain(sc, c1)
    @test sc1p.phCloud == 0.0
    @test sc1p.aLiq ≈ 3.0 * vliq / 1.0e-3 rtol = 1e-13 atol = 0.0
    @test 0.0 < sc1p.Br_conc_Cld < scp.Br_conc_Cld   # no-boost < boosted
end

# ———— ⑤b: the cloud family (Cld_Params + Henry + Get_Halide_CldConc) ————————

@testset "_l2g_halide: CALC_KH → CALC_HEFF → L2G (henry_mod.F90:111/:199/:201)" begin
    # CALC_KH mirror at TK = 298.15 exactly (the tref term vanishes)
    kh_cl = 1.0 * exp(9000.0 * (1.0 / 298.15 - 1.0 / 298.15)) * 8.3144598 *
            298.15 / 101.325
    @test _l2g_halide(1.0, 9000.0, -6.3, 298.15, 1.0, 0.0) ≈
          kh_cl * 1.0 rtol = 1e-13 atol = 0.0     # pH = 0: NO boost (★ gate)
    # pH = 3.04, pKa = -6.3: boost = 1 + 10^9.34
    @test _l2g_halide(1.0, 9000.0, -6.3, 298.15, 2.0e-8, 3.040594513923701) ≈
          kh_cl * (1.0 + 10.0^(3.040594513923701 + 6.3)) * 2.0e-8 rtol = 1e-13 atol = 0.0
    # pKa ≤ -100 disables the boost branch (:200 second conjunct)
    @test _l2g_halide(1.0, 9000.0, -120.0, 298.15, 1.0, 5.0) ≈
          kh_cl * 1.0 rtol = 1e-13 atol = 0.0
    # a different T exercises the tref exponent (TK = 273.15)
    kh_273 = 7.5e-1 * exp(10200.0 * (1.0 / 273.15 - 1.0 / 298.15)) *
             8.3144598 * 273.15 / 101.325
    @test _l2g_halide(7.5e-1, 10200.0, -9.0, 273.15, 1.0e-7, 0.0) ≈
          kh_273 * 1.0e-7 rtol = 1e-13 atol = 0.0
end

@testset "statechain_cld: Cld_Params geometry mirrors (RLF:281-417)" begin
    # the K-dump timeline t=0 met: marine box, T = 298, Heymsfield ≥ 217 branch
    sc = HetScenario(; T = 298.0, NUMDEN = 2.4627323169656582e19,
                     CldFr = 0.05, QL = 1.0e-6, QICE = 1.0e-7)
    r = statechain_cld(sc, Dict{String,Float64}(), 3.04)
    ad = 2.4627323169656582e19 * 1.0e3 * 28.9644 / 6.022140857e23
    vliq = 1.0e-6 * ad / 1.0e-3 / 1.0e6
    vice = 1.0e-7 * ad / 0.91e-3 / 1.0e6
    rice = 0.5 * 308.4 * exp(0.0152 * (298.0 - 273.15)) / 1.0e4
    @test vliq ≈ 1.1844884670640991e-9 rtol = 1e-12 atol = 0.0  # 16-digit anchor
    @test r.aLiq ≈ 3.0 * vliq / 1.0e-3 rtol = 1e-13 atol = 0.0
    @test r.aLiq ≈ 3.5534654011922973e-6 rtol = 1e-9 atol = 0.0  # ≠ frozen 1e-6 (3.55×)
    @test r.rLiq == 1.0e-3                                     # CLDR_MARI
    @test r.rIce ≈ rice rtol = 1e-13 atol = 0.0
    @test r.rIce ≈ 0.0224986 rtol = 1e-4 atol = 0.0            # hand anchor
    @test r.aIce ≈ 3.0 * vice / rice * 2.25 rtol = 1e-13 atol = 0.0
    @test r.aIce ≈ 3.9054e-8 rtol = 1e-3 atol = 0.0            # hand anchor
    # T = 200: the < 202 branch (α = 83.3, β = 0.0184)
    sc2 = with_overrides(sc; T = 200.0)
    r2 = statechain_cld(sc2, Dict{String,Float64}(), 3.04)
    @test r2.rIce ≈ 0.5 * 83.3 * exp(0.0184 * (200.0 - 273.15)) / 1.0e4 rtol = 1e-13 atol = 0.0
    # T = 210: the 202-217 branch (α = 9.1744e4, β = 0.117)
    sc3 = with_overrides(sc; T = 210.0)
    r3 = statechain_cld(sc3, Dict{String,Float64}(), 3.04)
    @test r3.rIce ≈ 0.5 * 9.1744e4 * exp(0.117 * (210.0 - 273.15)) / 1.0e4 rtol = 1e-13 atol = 0.0
    # no-cloud exit: QL + QI ≤ 0 → CONT radii, zero areas
    sc4 = with_overrides(sc; QL = 0.0, QICE = 0.0)
    r4 = statechain_cld(sc4, Dict{String,Float64}(), 3.04)
    @test r4.rLiq == 6.0e-4 && r4.rIce == 38.5e-4
    @test r4.aLiq == 0.0 && r4.aIce == 0.0
    # CLDF ≤ 0 also exits (QL > 0, but CldFr = 0)
    sc5 = with_overrides(sc; CldFr = 0.0)
    @test statechain_cld(sc5, Dict{String,Float64}(), 3.04).aLiq == 0.0
    # CldFr > 1 clamps to 1 inside V_tot (geometry itself is clamp-free)
    sc6 = with_overrides(sc; CldFr = 2.0)
    r6 = statechain_cld(sc6, Dict{String,Float64}(), 3.04)
    @test r6.aLiq ≈ r.aLiq rtol = 1e-13 atol = 0.0
end

@testset "statechain_cld: the K-dump pin row to 16 digits (HSF:1070-1141)" begin
    # the dump's row-0 pin: box IC + the 6 reservoir seeds ONLY (HBr = HCl = 0
    # — frac_CldG = 0 in the dump proves it; educt_pin_kpp.csv's HBr 2.5e7 is
    # the diff script's approximation, not row-0 composition), pH = the
    # gate-on Newton value the dump exported
    sc = HetScenario(; T = 298.0, NUMDEN = 2.4627323169656582e19,
                     CldFr = 0.05, QL = 1.0e-6, QICE = 1.0e-7,
                     educt_conc = Dict("BrSALA" => 1.0e7, "BrSALC" => 1.0e7,
                                       "SALACL" => 4.0e8, "SALCCL" => 4.0e8))
    ph = 3.040594513923701
    r = statechain_cld(sc, Dict{String,Float64}(), ph)
    # the K dump's PIN row (kpp_hetrow_inputs.csv) — 16-digit anchors
    @test r.Br_conc_Cld ≈ 1.1916158876317528e-06 rtol = 1e-12 atol = 0.0
    @test r.Cl_conc_Cld ≈ 4.762777027776719e-05 rtol = 1e-12 atol = 0.0
    @test r.frac_Br_CldA ≈ 0.41176470588235287 rtol = 1e-12 atol = 0.0  # 0.7/1.7
    @test r.frac_Br_CldC ≈ 0.5882352941176471 rtol = 1e-12 atol = 0.0   # 1.0/1.7
    @test r.frac_Br_CldG == 0.0                    # HBr = 0 in the pin row
    @test r.Br_over_Cl_Cld ≈
          1.1916158876317528e-06 / 4.762777027776719e-05 rtol = 1e-12 atol = 0.0
    @test r.Cl_conc_Cld > r.Br_conc_Cld            # 8e8 Cl vs 1.7e7 Br total
    # gas-only composition sends the whole split to CldG — note the base
    # scenario's educt_conc DEFAULT carries the prescribed reservoirs, so
    # empty it explicitly
    scg = HetScenario(; T = 298.0, NUMDEN = 2.4627323169656582e19,
                      CldFr = 0.05, QL = 1.0e-6, QICE = 1.0e-7,
                      educt_conc = Dict{String,Float64}())
    r2 = statechain_cld(scg, Dict("HBr" => 5.0e7), ph)
    @test r2.frac_Br_CldG == 1.0 && r2.frac_Br_CldA == 0.0
    @test r2.frac_Br_CldC == 0.0
    # state beats prescribed (merge order): c's BrSALA wins over educt_conc
    r3 = statechain_cld(sc, Dict("BrSALA" => 0.0), ph)
    @test r3.frac_Br_CldA == 0.0 && r3.frac_Br_CldC == 1.0
    # V_tot < 1e-20: entry zeroing — split members, concs, fracs ALL 0
    sc0 = with_overrides(sc; QL = 0.0)             # QI > 0 keeps geometry on
    r0 = statechain_cld(sc0, Dict{String,Float64}(), ph)
    @test r0.Br_conc_Cld == 0.0 && r0.Cl_conc_Cld == 0.0
    @test r0.frac_Br_CldA == 0.0 && r0.frac_Br_CldC == 0.0
    @test r0.Br_over_Cl_Cld == 0.0
    @test r0.aLiq == 0.0 && r0.rLiq == 1.0e-3      # not the no-cloud exit
    # the ★pH > 0 Henry gate: same state at pH = 0 loses the boost —
    # Br (pKa = -9, boost 10^12.04 at pH 3.04) collapses ~6 orders; Cl
    # (pKa = -6.3, boost 10^9.34) collapses ~4.5 orders
    rg = statechain_cld(sc, Dict{String,Float64}(), 0.0)
    @test 0.0 < rg.Br_conc_Cld < r.Br_conc_Cld / 1.0e5
    @test 0.0 < rg.Cl_conc_Cld < r.Cl_conc_Cld / 1.0e3
    @test rg.frac_Br_CldA ≈ r.frac_Br_CldA rtol = 1e-9 atol = 0.0  # split is
    @test rg.frac_Br_CldC ≈ r.frac_Br_CldC rtol = 1e-9 atol = 0.0  # boost-free
end

# ———— ⑥: the gamma_SO2 derivation chain (fix ② 2026-11-04, HSF:290-749) ————

using .GEOS_Chem_Het: statechain_so2_gammas, _SURF_IDX   # ⑥ (module-internal)

# the KPP pin state — t0_hetrow_dump row 0 of the deplete run: T = 298, the
# timeline numden, box-IC SO2 + the four gas-educt pins, SUL/ORC area+radi
# pins (all molec/cm³ / cm²/cm³ / cm; ars_l1k + kiir1_ltd are exported, the
# SO2uptkBy* consumer form — RLF:1195-1315: Σ ars_l1k(SUL,ORC) then the
# order-2 rows fold kIIR1Ltd(C(educt), C(SO2), k), educt limiting)
function _gam_pin_scen()
    sc = HetScenario(; T = 298.0, NUMDEN = 2.4627323169656582e19,
                     educt_conc = Dict{String,Float64}(),
                     chain_conc = Dict{String,Float64}())
    sc.xArea[_SURF_IDX["SUL"]] = 2.0e-7
    sc.xArea[_SURF_IDX["ORC"]] = 5.0e-7
    sc.xRadi[_SURF_IDX["SUL"]] = 8.0e-6
    sc.xRadi[_SURF_IDX["ORC"]] = 8.0e-6
    sc
end
const _GAM_PIN_C = Dict("SO2" => 9.850929109191465e9,
                        "H2O2" => 2.462732277297866e10,
                        "CH2O" => 2.462732277297866e10,
                        "NO2" => 4.925464554595732e10,
                        "O3" => 9.850929109191464e11)

@testset "statechain_so2_gammas: the KPP pin γ anchors (HSF:290-749)" begin
    gam = statechain_so2_gammas(_gam_pin_scen(), _GAM_PIN_C)
    # TMIO2: ALWC = 0 kills the whole metal block → kchemTMI = 0 → both SafeDiv
    # terms 0 → γ = 1/(1/MACOEFF_SO2) alone (the validated frame artifact)
    @test gam.gamma_SO2_TMI ≈ 1.0 / (1.0 / 0.11) rtol = 1e-15 atol = 0.0
    # the other four: 16-digit anchors from the frame-validating mirror
    # (itself pinned to reproduce the KPP RCONST dump r_884..888 below)
    @test gam.gamma_SO2_H2O2 ≈ 5.815652805811619e-07 rtol = 1e-10 atol = 0.0
    @test gam.gamma_SO2_O3 ≈ 2.858095468050146e-14 rtol = 1e-10 atol = 0.0
    # NO2: NO Henry_K0/CR in the 14.8.0 DB → CALC_KH −999, never checked →
    # γ comes out NEGATIVE (Ars_L1k's signed guard then zeroes the row)
    @test gam.gamma_SO2_NO2 ≈ -8.251975424441886e-09 rtol = 1e-10 atol = 0.0
    @test gam.gamma_SO2_CH2O ≈ 5.137476623750452e-22 rtol = 1e-10 atol = 0.0
end

@testset "statechain_so2_gammas: pin row rates vs KPP RCONST (RLF:1195-1315)" begin
    sc = _gam_pin_scen()
    gam = statechain_so2_gammas(sc, _GAM_PIN_C)
    srMw = sqrt(64.04)                             # SR_MW(ind_SO2)
    surf(γ) = ars_l1k(sc, 2.0e-7, 8.0e-6, γ, srMw) +
              ars_l1k(sc, 5.0e-7, 8.0e-6, γ, srMw) # SUL + ORC
    # r_886 SO2uptkByTMIO2 (order 1): pre-fix 5.4926e-7 (1051× off the literal
    # γ = 1e-4); derived γ = 0.11 closes it
    @test surf(gam.gamma_SO2_TMI) ≈ 5.7738279061970966e-04 rtol = 1e-9 atol = 0.0
    # r_884/r_885/r_888 order 2, educt limiting: kIIR1Ltd(C(educt), C(SO2), k)
    @test kiir1_ltd(_GAM_PIN_C["H2O2"], _GAM_PIN_C["SO2"],
                    surf(gam.gamma_SO2_H2O2)) ≈ 3.2427751079456192e-19 rtol = 1e-9 atol = 0.0
    @test kiir1_ltd(_GAM_PIN_C["O3"], _GAM_PIN_C["SO2"],
                    surf(gam.gamma_SO2_O3)) ≈ 1.5936582528542024e-26 rtol = 1e-6 atol = 0.0
    # r_887 NO2: negative γ → Ars_L1k guard → k = 0 (the −999 Henry trap)
    @test kiir1_ltd(_GAM_PIN_C["NO2"], _GAM_PIN_C["SO2"],
                    surf(gam.gamma_SO2_NO2)) == 0.0
    @test kiir1_ltd(_GAM_PIN_C["CH2O"], _GAM_PIN_C["SO2"],
                    surf(gam.gamma_SO2_CH2O)) ≈ 2.8646286086837995e-34 rtol = 1e-9 atol = 0.0
end

@testset "statechain_so2_gammas: independent mirror at T = 288" begin
    # a full inline transcription of the HSF chain at a SECOND temperature —
    # catches constant/branch slips the T = 298 pin anchors cannot (the
    # 1/298.0 H2O2 ref, Inv_T297 = 1/297, the box RGASLATM/RSTARG literals,
    # the T-dependent Henry/D_a set).  Frame artifacts: pH_a = 0 → Hplus = 1,
    # hydroxide = 1e-14, ALWC = 0, IONIC_a = 0 (every ff = 1 exactly).
    TK = 288.0
    sc = with_overrides(_gam_pin_scen(); T = TK)
    gam = statechain_so2_gammas(sc, _GAM_PIN_C)
    tref = 298.15 / TK - 1.0
    Ks1 = 1.30e-2 * exp(6.75 * tref)
    Ks2 = 6.31e-8 * exp(5.05 * tref)
    HCSO2 = 1.22 * exp(10.55 * tref)
    HEFF_a = HCSO2 * (1.0 + Ks1 + Ks1 * Ks2)         # Hplus = 1
    airden = 2.4627323169656582e19 * 1.0e3 * 28.9644 / 6.022140857e23
    PATM = airden * 8.3144598 * TK * 10.0 / 28.9644 / 1013.25
    cnvfac = 1.0e3 * 28.9644 / (airden * 6.022140857e23)
    SIV = HEFF_a * (_GAM_PIN_C["SO2"] * cnvfac) * PATM   # XSO2g = 1 (ALWC = 0)
    HSO3 = SIV / (1.0 + 1.0 / Ks1 + Ks2)                # XHSO3 (Hplus = 1)
    SO3a = SIV / (1.0 + 1.0 / Ks2 + 1.0 / (Ks1 * Ks2))  # XSO3
    SO2a = SIV / (1.0 + Ks1 + Ks1 * Ks2)                # XSO2aq
    frg = 4.0 * 8.2057e-2 * TK                          # FOUR_RGASLATM_T (box)
    speed = sqrt(8.0 * 8.3145 * TK / (pi * 0.06404)) * 100.0
    sd(a, b, d = 0.0) = b == 0.0 ? d : a / b
    res(v1, v2, v3) = sd(1.0, v1 + sd(v2, v3, 0.0), 0.0)
    rdc(l) = (x = 8.0e-6 / l; x > 1000.0 ? 1.0 : x < 0.1 ? x / 3.0 :
              (y = exp(-2.0 * x); (1.0 + y) / (1.0 - y) - 1.0 / x))
    # TMI: metals dead → γ = 1/(1/0.11) at every T
    @test gam.gamma_SO2_TMI ≈ 1.0 / (1.0 / 0.11) rtol = 1e-15 atol = 0.0
    # H2O2 — 1/298.0 (NOT 298.15), CALC_KH(8.3e4, 7400), HEFF without boost
    kch = (7.45e7 * exp(-4430.0 * (1.0 / TK - 1.0 / 298.0)) * HSO3) / 14.0
    KH = 8.3e4 * exp(7400.0 * (1.0 / TK - 1.0 / 298.15)) * 8.3144598 * TK / 101.325
    gH = res(1.0 / 0.11, sd(speed, (frg * KH) * sqrt(1.32e-5 * kch), 0.0),
             rdc(sqrt(sd(1.32e-5, kch, 0.0))))
    @test gam.gamma_SO2_H2O2 ≈ gH rtol = 1e-12 atol = 0.0
    # O3 — KO0 = 2.4e4 LIVE on the SO2aq term (KO1/KO2 = case aliases of
    # kO1/kO2), plain KH_O3, D_aO3 T-dependent
    kO1 = 3.49e12 * exp(-4.83e3 / TK)
    kO2 = 7.32e14 * exp(-4.03e3 / TK)
    kch = 2.40e4 * SO2a + kO1 * HSO3 + kO2 * SO3a
    D = 1.10e-2 * exp(-1896.0 / TK)
    KH = 1.01325e-2 * exp(2800.0 * (1.0 / TK - 1.0 / 298.15)) * 8.3144598 * TK / 101.325
    gO = res(1.0 / 2.0e-3, sd(speed, (frg * KH) * sqrt(D * kch), 0.0),
             rdc(sqrt(sd(D, kch, 0.0))))
    @test gam.gamma_SO2_O3 ≈ gO rtol = 1e-12 atol = 0.0
    # NO2 — the −999 Henry trap: KH = −999 → val2 < 0 → γ < 0 at every T
    kch = 2.0e6 * SIV                                  # pH_a = 0 < 5 branch
    gN = res(1.0 / 2.0e-4,
             sd(speed, (frg * (-999.0)) * sqrt(2.0e-5 * kch), 0.0),
             rdc(sqrt(sd(2.0e-5, kch, 0.0))))
    @test gam.gamma_SO2_NO2 ≈ gN rtol = 1e-12 atol = 0.0
    @test gam.gamma_SO2_NO2 < 0.0                      # the row-zeroing sign
    # CH2O — inline KH_CH2O = 2.5·exp(21.6·tref), k9/k10
    kch = 7.9e2 * exp(-4.9e3 / TK) * HSO3 + 2.5e7 * exp(-1.8e3 / TK) * SO3a
    gC = res(1.0 / 0.04, sd(speed, (frg * (2.5 * exp(21.6 * tref))) *
                            sqrt(1.52e-6 * kch), 0.0),
             rdc(sqrt(sd(1.52e-6, kch, 0.0))))
    @test gam.gamma_SO2_CH2O ≈ gC rtol = 1e-12 atol = 0.0
end

@testset "statechain capstone carries ⑥ in BOTH branches" begin
    sc_on = with_overrides(_gam_pin_scen(); CldFr = 0.05, QL = 1.0e-6)
    d = statechain_so2_gammas(sc_on, _GAM_PIN_C)
    # gate ON: the derived γ's ride along (HSF:745-749, SetHetState domain)
    scp = statechain(sc_on, _GAM_PIN_C)
    @test scp.gamma_SO2_TMI == d.gamma_SO2_TMI
    @test scp.gamma_SO2_H2O2 == d.gamma_SO2_H2O2
    @test scp.gamma_SO2_O3 == d.gamma_SO2_O3
    @test scp.gamma_SO2_NO2 == d.gamma_SO2_NO2
    @test scp.gamma_SO2_CH2O == d.gamma_SO2_CH2O
    @test scp.gamma_SO2_TMI ≈ 0.11 rtol = 1e-12 atol = 0.0   # NOT the 1e-4 literal
    # the old base literals must NOT survive the override (a base still
    # carrying them — e.g. a stale driver — gets the derived values anyway)
    sc_lit = with_overrides(sc_on; gamma_SO2_TMI = 1.0e-4,
                            gamma_SO2_H2O2 = 5.0e-5)
    @test statechain(sc_lit, _GAM_PIN_C).gamma_SO2_TMI == d.gamma_SO2_TMI
    @test statechain(sc_lit, _GAM_PIN_C).gamma_SO2_H2O2 == d.gamma_SO2_H2O2
    # gate OFF (no SO2 → the v/v floor closes SET_SO2): ⑥ still runs — the
    # γ's collapse to their macoeff-only limits (SIV = 0 → kchem = 0 → both
    # SafeDiv terms 0; NO2's −999·0 = −0.0 → still the SafeDiv 0-default)
    c_off = Dict("H2O2" => 2.462732277297866e10, "O3" => 9.850929109191464e11,
                 "NO2" => 4.925464554595732e10,
                 "CH2O" => 2.462732277297866e10)
    d0 = statechain_so2_gammas(sc_on, c_off)
    sc0p = statechain(sc_on, c_off)
    @test sc0p.phCloud == 0.0                        # gate off (dry-SO2 proof)
    @test sc0p.gamma_SO2_TMI == d0.gamma_SO2_TMI
    @test sc0p.gamma_SO2_TMI ≈ 1.0 / (1.0 / 0.11) rtol = 1e-15 atol = 0.0
    @test sc0p.gamma_SO2_H2O2 == d0.gamma_SO2_H2O2
    @test sc0p.gamma_SO2_H2O2 ≈ 0.11 rtol = 1e-12 atol = 0.0
    @test sc0p.gamma_SO2_O3 == d0.gamma_SO2_O3
    @test sc0p.gamma_SO2_O3 ≈ 2.0e-3 rtol = 1e-12 atol = 0.0
    @test sc0p.gamma_SO2_NO2 == d0.gamma_SO2_NO2
    @test sc0p.gamma_SO2_NO2 ≈ 2.0e-4 rtol = 1e-12 atol = 0.0
    @test sc0p.gamma_SO2_CH2O == d0.gamma_SO2_CH2O
    @test sc0p.gamma_SO2_CH2O ≈ 0.04 rtol = 1e-12 atol = 0.0
    # RH≥50 (HSF:736-742) gates ONLY the State_Chm%GammaSO2 diagnostic
    # export — the H%gamma_SO2_* members are unconditional: RELHUM-free
    g30 = statechain_so2_gammas(with_overrides(sc_on; RELHUM = 30.0), _GAM_PIN_C)
    g60 = statechain_so2_gammas(with_overrides(sc_on; RELHUM = 60.0), _GAM_PIN_C)
    @test g30 == g60                             # fieldwise bit-equal
    # negative-SO2 robustness (the deplete-box crash, 2026-11-04): at fuel
    # exhaustion Rodas5P crosses zero (pre-fix end state −7.5e3) — the SIV
    # clamp keeps the chain finite, on the macoeff-only kchem = 0 limits
    c_neg = Dict("SO2" => -1.0e3, "H2O2" => 1.0e10, "O3" => 1.0e11,
                 "NO2" => 1.0e10, "CH2O" => 1.0e10)
    dn = statechain_so2_gammas(sc_on, c_neg)
    @test dn.gamma_SO2_TMI ≈ 1.0 / (1.0 / 0.11) rtol = 1e-15 atol = 0.0
    @test dn.gamma_SO2_H2O2 ≈ 0.11 rtol = 1e-12 atol = 0.0
    @test dn.gamma_SO2_O3 ≈ 2.0e-3 rtol = 1e-12 atol = 0.0
    @test dn.gamma_SO2_NO2 ≈ 2.0e-4 rtol = 1e-12 atol = 0.0
    @test dn.gamma_SO2_CH2O ≈ 0.04 rtol = 1e-12 atol = 0.0
end

# ═════════════════════════════════════════════════════════════════════════════
# ⑤c — the HSO3⁻/SO3²⁻ cloud speciation family (fix ③, 2026-11-04; design
# doc §5).  Mirrors: AQCHEM_SO2's S(IV) block (SCF:3346-3366 — the SAME
# two-constant-sets members `_kcl_chain` carries, Ks1/Ks2/HCSO2 tref = 298.15/
# T − 1, R = 0.08205 the AQCHEM local) + SetStateHet's unconditional copies
# and derivations (HSF:196-201, :761-787).  The pin state is the K-dump pin
# row ⑤b pre-validated to 16 digits (T = 298, timeline numden, seeded SO2,
# pHCloud 3.040594513923701).
# ═════════════════════════════════════════════════════════════════════════════
using .GEOS_Chem_Het: statechain_siv                    # ⑤c (module-internal)

# independent transcription of AQCHEM_SO2 :3346-3366 (SIV/hso3/so3, the
# op order `_kcl_chain` spells) + HSF:199-201/:763-787 (TSO3/fracs/molar
# ratios; the inner SafeDiv quotient collapses to x_aq·1e-3·AVO·LWC on
# the ①-derived LWC carrier)
function _siv_mirror(T, ph, LWC, so2c, numden, P)
    h = 10.0^(-ph)
    tref = 298.15 / T - 1.0
    Ks1  = 1.30e-2 * exp(6.75 * tref)
    Ks2  = 6.31e-8 * exp(5.05 * tref)
    XHSO3  = 1.0 / (1.0 + h / Ks1 + Ks2 / h)
    XSO3   = 1.0 / (1.0 + h / Ks2 + h * h / (Ks1 * Ks2))
    HCSO2  = 1.22 * exp(10.55 * tref)
    FHCSO2 = HCSO2 * (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    XSO2g  = 1.0 / (1.0 + FHCSO2 * 0.08205 * T * LWC)   # R = 0.08205 (:3301)
    SIV = FHCSO2 * XSO2g * (so2c * (1.0 / numden)) * P   # SO2 v/v arg (:1353)
    hso3 = SIV * XHSO3                                   # HSO3aq (:3363)
    so3  = SIV * XSO3                                    # SO3aq (:3366)
    tso3 = hso3 + so3                                    # HSF:199
    AVO_T = 6.022140857e23
    (HSO3_aq = hso3, SO3_aq = so3, TSO3_aq = tso3,
     frac_HSO3_aq = hso3 / tso3, frac_SO3_aq = so3 / tso3,
     HSO3m = hso3 * 1.0e-3 * AVO_T * LWC / so2c,
     SO3mm = so3 * 1.0e-3 * AVO_T * LWC / so2c)
end

@testset "statechain_siv: the K-dump pin state (SCF:3346-3366 + HSF:196-201)" begin
    ph = 3.040594513923701          # the dump's gate-on Newton root (⑤b pin)
    numden = 2.4627323169656582e19  # the timeline numden
    sc = HetScenario(; T = 298.0, NUMDEN = numden, CldFr = 0.05, QL = 1.0e-6)
    met = statechain_met(sc)
    # gate-consistent intermediate (exactly what the capstone passes)
    sc1 = with_overrides(sc; phCloud = ph, LWC = met.LWC)
    cpin = Dict("SO2" => 9.850929109191465e9)
    s = statechain_siv(sc1, cpin)
    m = _siv_mirror(298.0, ph, met.LWC, 9.850929109191465e9, numden, 1.0)
    @test s.HSO3_aq      ≈ m.HSO3_aq      rtol = 1e-12 atol = 0.0
    @test s.SO3_aq       ≈ m.SO3_aq       rtol = 1e-12 atol = 0.0
    @test s.TSO3_aq      ≈ m.TSO3_aq      rtol = 1e-12 atol = 0.0
    @test s.frac_HSO3_aq ≈ m.frac_HSO3_aq rtol = 1e-12 atol = 0.0
    @test s.frac_SO3_aq  ≈ m.frac_SO3_aq  rtol = 1e-12 atol = 0.0
    @test s.HSO3m        ≈ m.HSO3m        rtol = 1e-12 atol = 0.0
    @test s.SO3mm        ≈ m.SO3mm        rtol = 1e-12 atol = 0.0
    @test s.frac_HSO3_aq + s.frac_SO3_aq ≈ 1.0 rtol = 1e-12 atol = 0.0
    # physical frame at pH 3.04 (HSO3⁻ dominates): the REAL magnitudes, not
    # the placeholder literals (3e-6 / 5e-8 / 1e-5 / 0.7 / 0.2 / 0.8 / 0.3)
    @test 1.0e-9 < s.HSO3_aq < 1.0e-8
    @test s.SO3_aq < 1.0e-11
    @test s.frac_HSO3_aq > 0.99
    @test 1.0e-6 < s.HSO3m < 1.0e-4
    @test s.SO3mm < 1.0e-8
    # consumer: Gam_HOBr_Cld's S(IV) k terms (RLF:1734-1735) on the derived
    # members — ~0.18 / ~2.4e-3 s⁻¹ at this state, vs the placeholder
    # literals' 2.6e7·3e-6 = 78 and 5e9·5e-8 = 250 (k_tot inflated ~19×)
    g = gam_hobr_cld(with_overrides(sc1; HSO3_aq = s.HSO3_aq,
                                    SO3_aq = s.SO3_aq))
    @test g[4] ≈ 2.6e7 * s.HSO3_aq rtol = 1e-12 atol = 0.0
    @test g[5] ≈ 5.0e9 * s.SO3_aq rtol = 1e-12 atol = 0.0
    @test g[4] < 1.0 && g[5] < 1.0e-2
end

@testset "statechain_siv: second-state mirror (T = 288, pH 4.2, P = 0.9)" begin
    # a different T/pH/LWC/P/SO2 quadrant — catches constant slips the pin
    # state cannot (every tref/Henry/booster term moves)
    sc = HetScenario(; T = 288.0, NUMDEN = 2.4e19, CldFr = 0.1, QL = 2.0e-6,
                     P_atm = 0.9)
    met = statechain_met(sc)
    sc1 = with_overrides(sc; phCloud = 4.2, LWC = met.LWC)
    s = statechain_siv(sc1, Dict("SO2" => 5.0e9))
    m = _siv_mirror(288.0, 4.2, met.LWC, 5.0e9, 2.4e19, 0.9)
    @test s.HSO3_aq      ≈ m.HSO3_aq      rtol = 1e-12 atol = 0.0
    @test s.SO3_aq       ≈ m.SO3_aq       rtol = 1e-12 atol = 0.0
    @test s.TSO3_aq      ≈ m.TSO3_aq      rtol = 1e-12 atol = 0.0
    @test s.frac_HSO3_aq ≈ m.frac_HSO3_aq rtol = 1e-12 atol = 0.0
    @test s.frac_SO3_aq  ≈ m.frac_SO3_aq  rtol = 1e-12 atol = 0.0
    @test s.HSO3m        ≈ m.HSO3m        rtol = 1e-12 atol = 0.0
    @test s.SO3mm        ≈ m.SO3mm        rtol = 1e-12 atol = 0.0
    # pH 4.2 shifts the split vs the pin (pH 3.04): more SO3²⁻ weight
    @test s.frac_SO3_aq > _siv_mirror(298.0, 3.040594513923701,
                                      statechain_met(HetScenario(;
                                          T = 298.0, NUMDEN = 2.4627323169656582e19,
                                          CldFr = 0.05, QL = 1.0e-6)).LWC,
                                      9.850929109191465e9,
                                      2.4627323169656582e19, 1.0).frac_SO3_aq
end

@testset "statechain_siv: gate-off arms (SCF:1010-1011 + SafeDiv guards)" begin
    sc = HetScenario(; T = 298.0, NUMDEN = 2.4627323169656582e19,
                     CldFr = 0.05, QL = 1.0e-6)
    met = statechain_met(sc)
    sc0 = with_overrides(sc; phCloud = 0.0, LWC = met.LWC)  # the gate-off marker
    # (a) cloud present, gate closed by the MARKER only: State_Chm holds the
    #     SCF:1010-1011 entry pair; the fracs land on EXACTLY 0.5 (1e-32 /
    #     2e-32), the molar ratios on the 1e-32 pair over the live LWC —
    #     ~1e-18 scale, inert
    s = statechain_siv(sc0, Dict("SO2" => 9.850929109191465e9))
    @test s.HSO3_aq == 1.0e-32 && s.SO3_aq == 1.0e-32
    @test s.TSO3_aq == 2.0e-32
    @test s.frac_HSO3_aq == 0.5 && s.frac_SO3_aq == 0.5
    @test 0.0 < s.HSO3m < 1.0e-15
    # (b) SO2 absent → C(ind_SO2) = 0: the HSF:771/:785 SafeDiv alternate —
    #     AND the v/v floor would close the gate anyway
    s0 = statechain_siv(sc0, Dict{String,Float64}())
    @test s0.HSO3m == 0.0 && s0.SO3mm == 0.0
    # (c) SO2 below the v/v floor (0.1 molec/cm³ → 4e-21 < 1e-20): gate off,
    #     ratios tiny-but-live on the entry pair (denominator nonzero)
    st = statechain_siv(sc0, Dict("SO2" => 0.1))
    @test st.HSO3_aq == 1.0e-32
    @test 0.0 < st.HSO3m < 1.0e-15
    # the placeholder literals are unreachable in every arm
    @test s.HSO3_aq != 3.0e-6 && s.frac_HSO3_aq != 0.8 && s.HSO3m != 0.7
end

@testset "statechain capstone carries ⑤c in BOTH branches" begin
    # the ⑤/⑤b capstone state (convergent Newton inputs), now asserting the
    # seven S(IV) overrides + the CONSUMER templates reading them
    sc = HetScenario(; T = 298.0, NUMDEN = 2.46e19, CldFr = 0.05, QL = 1.0e-6,
                     educt_conc = Dict("SALACL" => 1.0e9, "SALCCL" => 1.0e8,
                                       "BrSALA" => 1.0e8, "BrSALC" => 1.0e7,
                                       "SALAAL" => 0.138, "SALCAL" => 1.0e-2))
    c = Dict("SO2" => 8.0e9, "HNO3" => 2.5e9, "HCl" => 2.5e9, "HBr" => 2.5e7,
             "NIT" => 1.5e9, "SO4" => 1.0e9)
    scp = statechain(sc, c)
    met = statechain_met(sc)
    # gate ON: mirror on the capstone's OWN Newton pH (the S(IV) arithmetic
    # is h-only downstream — phCloud/LWC are the two inputs it sees)
    m = _siv_mirror(298.0, scp.phCloud, met.LWC, 8.0e9, 2.46e19, 1.0)
    @test scp.HSO3_aq      ≈ m.HSO3_aq      rtol = 1e-12 atol = 0.0
    @test scp.SO3_aq       ≈ m.SO3_aq       rtol = 1e-12 atol = 0.0
    @test scp.TSO3_aq      ≈ m.TSO3_aq      rtol = 1e-12 atol = 0.0
    @test scp.frac_HSO3_aq ≈ m.frac_HSO3_aq rtol = 1e-12 atol = 0.0
    @test scp.frac_SO3_aq  ≈ m.frac_SO3_aq  rtol = 1e-12 atol = 0.0
    @test scp.HSO3m        ≈ m.HSO3m        rtol = 1e-12 atol = 0.0
    @test scp.SO3mm        ≈ m.SO3mm        rtol = 1e-12 atol = 0.0
    # consumer integration — Gam_HOBr_Cld (RLF:1734-1735): the k terms read
    # the DERIVED members; whatever the Newton pH here, they sit far under
    # the placeholder products (78 / 250 s⁻¹) — k_tot depolluted
    g = gam_hobr_cld(scp)
    @test g[4] ≈ 2.6e7 * scp.HSO3_aq rtol = 1e-12 atol = 0.0
    @test g[5] ≈ 5.0e9 * scp.SO3_aq  rtol = 1e-12 atol = 0.0
    @test g[4] < 0.1 * 78.0 && g[5] < 0.1 * 250.0
    # Gam_HOCl_Cld (RLF:2235): brSO3 = 2.8e5·TSO3 / k_tot on the derived
    # members (TSO3 ~7e-9, not the 1e-5 placeholder)
    @test scp.TSO3_aq < 1.0e-8 && scp.TSO3_aq != 1.0e-5
    kcl_m = 1.5e4 * scp.H_conc_lCl * scp.Cl_conc_Cld
    kso3_m = 2.8e5 * scp.TSO3_aq
    @test gam_hocl_cld(scp)[3] ≈ kso3_m / (kcl_m + kso3_m) rtol = 1e-12 atol = 0.0
    # gate OFF (dry): the entry pair, fracs exactly 0.5, ratios 0 (LWC = 0
    # numerator) — never the placeholders
    sc0p = statechain(with_overrides(sc; QL = 0.0), c)
    @test sc0p.HSO3_aq == 1.0e-32 && sc0p.SO3_aq == 1.0e-32
    @test sc0p.TSO3_aq == 2.0e-32
    @test sc0p.frac_HSO3_aq == 0.5 && sc0p.frac_SO3_aq == 0.5
    @test sc0p.HSO3m == 0.0 && sc0p.SO3mm == 0.0
    # gate OFF with cloud (SO2 starved): members inert-but-live on the entry
    # pair over the ①-derived LWC
    sc1p = statechain(sc, Dict("HNO3" => 2.5e9, "HCl" => 2.5e9, "HBr" => 2.5e7,
                               "NIT" => 1.5e9, "SO4" => 1.0e9, "SO2" => 0.1))
    @test sc1p.phCloud == 0.0                        # v/v floor closed it
    @test sc1p.HSO3_aq == 1.0e-32
    @test sc1p.frac_HSO3_aq == 0.5
    @test 0.0 < sc1p.HSO3m < 1.0e-15
    @test sc1p.HSO3m != 0.7 && sc1p.SO3mm != 0.2
end
