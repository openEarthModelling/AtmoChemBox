# julia_runner/test/test_statechain.jl — the Gap-3 statechain SEAM: the
# scenario arity ((t, c) -> HetScenario beside the constant and t -> sc
# forms, normalized by scenario_applier), the HetScenario QL/chain_conc
# fields the SET_SO2 state-derivation chain will consume, and the
# geos_het_c_species extension (SO4/SO4s/HMS/HCl/HNO3/HCOOH/ACTA — the
# chain's box-constant tracer reads).  Task 2 adds the first two chain
# segments (SCF = fullchem_SulfurChemFuncs.F90, 14.8.0): statechain_met
# (① LWC/AIRDEN/P_atm) and statechain_ions (② the ten ion-balance
# inputs) — mirror tests computed from the same SCF lines, plus the two
# non-mirror anchors (the t=0 oracle LWC; the educt_conc SALACL/SALCCL
# read).  The seam tests must behave exactly as before.
#
# Run (Slurm):
#   srun -c 2 --mem=8G julia \
#        --project=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl \
#        julia_runner/test/test_statechain.jl

include(joinpath(@__DIR__, "..", "src", "GeosRates.jl"))
using .GeosRates
include(joinpath(@__DIR__, "..", "src", "GeosHetRates.jl"))
using .GeosHetRates
using ChemMechSim
using Test
using .GeosHetRates: scenario_applier   # the seam under test (module-internal)
using .GeosHetRates: statechain_met, statechain_ions  # Task 2: SCF segments ① ②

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
    hets = []  # geos_het_c_species base list already carries O3/NIT/SALACL/NITs/SALCCL
    names = geos_het_c_species(hets)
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
