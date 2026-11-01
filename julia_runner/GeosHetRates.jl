# GeosHetRates.jl — GEOS-Chem heterogeneous rate families for ChemMechSim,
# as a STANDALONE extension module (the GeosRates.jl/WrfRates.jl pattern:
# no ChemMechSim source file is modified). Lives in the
# kpp-cantera-converter_geoschem repository; loads into any unmodified
# ChemMechSim via
#
#     include("GeosHetRates.jl"); using .GeosHetRates
#     mech = load_mechanism("fullchem_het.yaml";
#                           rate_type_handlers = geos_het_handlers())
#
# Families: `gc-het-uptake` (62 rows) + `gc-het-sulfate-seasalt` (GeosKMT,
# 6 K_MT rows) + `gc-het-halide-uptake` (41 rows, P2 2026-10-31 — same
# GeosHetUptake struct via the state-second-order/tail/branch extensions,
# so the driver's het_type is unchanged) + `gc-het-aqueous` (GeosKCld, 6
# K_CLD rows, P3 2026-10-31 — in-cloud S(IV) chemistry; no γ, the RHS
# keeps the AQCHEM_SO2 product formulas over ~29 shared tick-resolved
# parameters).
#
# == Schema contract =========================================================
# The YAML `het-params` section is produced by the converter's hand-authored
# lookup tables (kpp_cantera_converter/parsers/rate_registry/het_uptake.py
# and het_halide.py — those module docstrings are the binding contract).
# Per row:
#
#   mw / mw-species : the uptaking species' MW [g/mol] (srMw = sqrt(mw))
#   terms           : additive rate contributions —
#       {surfaces: [DU1..DU7,SUL,BKC,ORC,SSA,SSC,SLA,IIC,ACL], gamma: <form>,
#        clear?, scale: <field>?, gate: <field>?, kheti: <index>?, branch?}
#           each surface contributes Ars_L1k(xArea(S)·[ClearFr]·[scale],
#           xRadi(S), gamma, srMw) · branch; `kheti` replaces the sum with
#           the direct rate xArea(S)·KHETI_SLA(i) (i = 1..11); ACL = derived
#           acidified fine sea-salt surface (aClArea/aClRadi).  `gate` may
#           name a Bool field or "trop"/"strat" (halide: per-term regime
#           gates).  `branch` (halide): a number, Float64 field, or grammar
#           tree — {"out": name} (the γ template's branch output), {"1-minus":
#           spec}, {"mul": [specs]}, {"br2-yield": {ratio, hi, form}}.
#       {cloud: {gamLiq, gamIce, brLiq, brIce}, gate?}
#           CloudHet entrainment-limited uptake (Holmes et al. 2019); branch
#           ratios are numbers, scenario fields, or the same grammar trees.
#       {n2o5-inorgorg: {geometry: SNA_ORG|SSC, mode: hno3|clno2, y-scale},
#        clear?}
#           McDuffie 2018 reactor: k_tmp·(1−y·Y_ClNO2) [hno3] or k_tmp·y·Y_ClNO2
#           [clno2], k_tmp = Ars_L1k(ClearFr·SA, Rp, gamma, srMw).
#   gates           : "troposphere" (0 if stratBox) | "stratosphere" (0 unless
#                     stratBox) | "rh>=35" (0 unless RELHUM ≥ CRITRH)
#   second-order    : educt species name — the Fortran wraps the 1st-order k in
#                     kIIR1Ltd(C(gas), C(educt), k) (HET_MIN_LIFE 1e-3 s floor).
#                     PRESCRIBED educt (option B): stripped from the equation
#                     at freeze time, its concentration read from
#                     HetScenario.educt_conc (row order 1).
#   state-second-order (halide, P2): the educt stays a STATE reactant (gas
#                     species — a real tracer, not a reservoir); row order 2,
#                     RHS = k_{j}_K2·[gas]·[educt] with k_K2 = kIIR1Ltd refreshed
#                     per tick from the STATE educt concentration.
#   tail            (halide, P2): "HSO3m"|"SO3mm" — the HOCl SO2 rows multiply
#                     the folded k by the scenario fraction AFTER kIIR1Ltd.
#
# Gamma forms ({"const": v} | {"T": [A,b]} | {"T2": [A,b0,b1,b2]} |
# {"Tlin": [a,b]} | {"Tlin-nomax": [a,b]} (no max(·,0) clamp — BrNO3's
# Deiber 2004 form goes negative at strat T and the ars guard zeroes it) |
# {"day-night": [d,n]} | {"rh": [[r0,v0],[r1,v1]]} | {"rh-step": [s,lo,hi]} |
# {"ice-nat": [ice,nat]} | {"ref": field} | {"lin": [a, field]} |
# {"from": "gam-no3"|"gam-o3-br"|"epox"|"gam-clno2"|"gam-clno3a"|
#  "gam-clno3i"|"gam-hobr-a"|"gam-hobr-c"|"gam-hobr-i"|"gam-hocl-c"|
#  "gam-hocl-a", ph/hp?, cl?, br?}).
#
# == The kernel taxonomy =====================================================
# Everything above reduces to five physics kernel groups plus one schema
# flag (decision 2026-10-30, halide templates added 2026-10-31; Fortran
# ground truth in parentheses):
#   1. ars_l1k       — Jacob 2000 resistor model     (rateLawUtilFuncs :77)
#   2. cloud_het     — entrainment-limited uptake     (rateLawUtilFuncs :142)
#   3. reactive gamma — gam_no3 / gam_o3_br / gam_epox
#                      (fullchem_RateLawFuncs :2982 / :3198 / :3305)
#   4. n2o5_inorgorg — Bertram&Thornton 2009 + McDuffie 2018 coating reactor
#                      (fullchem_RateLawFuncs :2697 + ClNO2_BT :2852)
#   5. Schwartz-γ halide templates — gam_clno2 / gam_clno3_aer / gam_clno3_ice
#      / gam_hobr_aer / gam_hobr_cld / gam_hobr_ice / gam_hocl_cld /
#      gam_hocl_aer (fullchem_RateLawFuncs :868-2542) + Br2_Yield (:1490):
#      the same 1/(1/α + 1/gb) resistor with reactive liquid-phase k terms;
#      several return BRANCH OUTPUTS (halide/S(IV) shares of k_tot) that the
#      branch grammar multiplies into the row.
# plus kIIR1Ltd (rateLawUtilFuncs :98) as the `second-order` /
# `state-second-order` schema flag.
#
# == Units / lowering ========================================================
# All evaluation is CGS exactly as the Fortran (cm, molec, s; areas cm²/cm³,
# radii cm, T K, NUMDEN molec/cm³): geos_het_k returns s⁻¹ for order-1 and
# prescribed rows (option B: the kIIR1Ltd fold returns the effective
# first-order rate with the prescribed educt concentration already folded
# in — see HetScenario.educt_conc); state-second-order rows return the
# SECOND-order row constant kII [cm³/molec/s] (their RHS is kII·[gas]·[educt]
# with both reactants in the equation, tail folded).  Direction A step 2
# lowers the law through its own ChemMechSim.symbolic_rate extension (the
# six gc-* gas-law seam, GeosRates.jl): the ars_l1k resistor lives IN the
# RHS over named default-0 scenario parameters (het_xArea_S, het_NUMDEN, …)
# that the law's refresh layer (geos_het_layer) writes on a dt grid.  All
# parameters default 0 — a layerless box is structurally zero-perturbation
# (γ=0 → area/Inf = 0, the float semantics of the Fortran γ<1e-30 guard).
#
# == Constants provenance ====================================================
# RSTARG/RGASLATM/AVO are GEOS-Chem PhysConstants values (the T-derived
# FOUR_R_T / EIGHT_RSTARG_T / FOUR_RGASLATM_T commonIncludeVars are assigned
# in the KPP-generated Update_RCONST, absent from this checkout).  FOUR_R_T
# multiplies Henry constants in M/bar, so it uses R in L·bar/(mol·K) =
# RSTARG/100; FOUR_RGASLATM_T pairs with HSTAR in mol/m³/atm (RGASLATM in
# L·atm/(mol·K) + the 1e-3 L→m³ fold in the Fortran).
#
# Tests: julia_runner/test_geos_het_rates.jl — every function recomputed at sampled
# environmental states against independent Julia transcriptions of the
# Fortran bodies (27 uptake functions at 4 states; the 33 halide functions
# at 7 states, including the kernel-γ functions the Python suite defers
# here); plus the decomposition invariant and the full-freeze census.

module GeosHetRates

import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData
using DynamicQuantities: @u_str
using ModelingToolkit: getname, unknowns, setp
using SciMLBase: DiscreteCallback

export GeosHetUptake, GeosKMT, GeosKCld, HetScenario, GammaSpec, geos_het_handlers,
       geos_het_k, HET_SURFACES, ars_l1k, cloud_het, gam_no3, gam_o3_br,
       gam_epox, n2o5_inorgorg, kiir1_ltd,
       gam_clno2, gam_clno3_aer, gam_clno3_ice, gam_hobr_aer, gam_hobr_cld,
       gam_hobr_ice, gam_hocl_cld, gam_hocl_aer, br2_yield,
       geos_het_c_species, geos_het_layer

# —— surface bins (Fortran aerosol indices 1..14; rateLawUtilFuncs.F90) ————————
const HET_SURFACES = ("DU1", "DU2", "DU3", "DU4", "DU5", "DU6", "DU7",
                      "SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC")
const ACL_IDX = 15                        # derived acidified fine sea-salt Cl surface
const _SURF_IDX = Dict{String,Int}(s => i for (i, s) in enumerate(HET_SURFACES))

# —— constants (PhysConstants / fullchem_RateLawFuncs.F90) ————————————————————
const HET_MIN_LIFE = 1.0e-3               # s (rateLawUtilFuncs.F90:30)
const HET_MIN_RATE = 1.0e3                # 1/HET_MIN_LIFE
const CRITRH       = 35.0                 # % (fullchem_RateLawFuncs.F90:62)
const CON_ATM_BAR  = 1.0 / 1.01325        # bar/atm (:65)
const INV_T298     = 1.0 / 298.15         # 1/K (:68)
const RSTARG       = 8.31446              # J/(mol·K) — EIGHT_RSTARG_T (SI)
const RGASLATM     = 8.206e-2             # L·atm/(mol·K) — FOUR_RGASLATM_T
const R_LBAR       = RSTARG / 100.0       # L·bar/(mol·K) — FOUR_R_T (H_X is M/bar)
const AVO          = 6.022140857e23       # molec/mol

# ChemMechSim lowers the ODE in mol/m³ and _mass_action is a pure product
# ∏c^ν, so a CGS row constant multiplying an order-N mass action must carry
# the factor ODE_X^(N-1) (the same per-order fold the gas-phase GeosRates
# laws apply at load via convert_afactor; BoxCore's solve_run contract
# assigns the fold to the law, not the driver).  Order-1 rows are exempt —
# k_CGS ≡ k_SI numerically, which is why the prescribed-educt rows and the
# uptake inline resistor never needed it.  geos_het_k stays pure CGS (the
# Fortran reference); symbolic_rate owns the fold, so the fixture
# decomposition tests scale their refs by the same factor.  Found 2026-11-01
# (P3): the order-2/3 rows had run raw-CGS since P1 — invisible to every
# CGS-vs-CGS test, exposed by the SO2-seeded box (order-2 S(IV) channels
# X-dead, early SO2 loss = the order-1 metal path alone).
const ODE_X        = 6.02214076e17        # (molec/cm³)/(mol/m³)

# ═════════════════════════════════════════════════════════════════════════════
# HetScenario — the environmental state (GEOS-Chem State_Het analog)
# ═════════════════════════════════════════════════════════════════════════════

"""
    HetScenario(; ...)

Environmental state for all heterogeneous rates — the analog of GEOS-Chem's
`State_Het` (fullchem_HetStateFuncs.F90).  Every field the schema can name:
scalar drivers (T, NUMDEN, RELHUM, SUNCOS, stratBox, natSurface), cloud
geometry (CldFr/ClearFr/aLiq/aIce/rLiq/rIce), the 14 surface bins
(xArea/xRadi/xH2O/xVol, index order `HET_SURFACES`; ACL lives in aClArea/
aClRadi/aClVol), sea-salt liquid water (AWATER_FINE/AWATER_COARSE, µg/m³),
halide concentrations (mol/L), the direct-rate lookup KHETI_SLA (1..11),
the HO2 uptake scenario parameter gamma_HO2, the P2 Schwartz-template inputs
(H⁺ activities, aqueous S(IV), Br⁻/Cl⁻ ratios, in-cloud Cl branch shares,
ice coverages), and the aerosol-composition inputs of the reactive-gamma
kernels (OMOC ratios, H⁺ activity, molalities).
"""
Base.@kwdef struct HetScenario
    T::Float64       = 298.15             # K
    NUMDEN::Float64  = 2.46e19            # molec/cm³ (air)
    RELHUM::Float64  = 50.0               # %
    SUNCOS::Float64  = 0.5                # cos(zenith)
    stratBox::Bool   = false
    natSurface::Bool = false
    # cloud
    CldFr::Float64   = 0.2                # cloudy fraction [1]
    ClearFr::Float64 = 0.8                # clear fraction [1]
    aLiq::Float64    = 1.0e-6             # liquid cloud surface area [cm²/cm³]
    aIce::Float64    = 1.0e-7             # ice cloud surface area [cm²/cm³]
    rLiq::Float64    = 1.0e-3             # liquid effective radius [cm]
    rIce::Float64    = 5.0e-3             # ice effective radius [cm]
    # 14 aerosol surface bins (HET_SURFACES order)
    xArea::Vector{Float64} = fill(1.0e-8, 14)   # cm²/cm³
    xRadi::Vector{Float64} = fill(1.0e-5, 14)   # cm
    xH2O::Vector{Float64}  = fill(1.0e-12, 14)  # liquid water volume [cm³/cm³]
    xVol::Vector{Float64}  = fill(1.0e-12, 14)  # wet particle volume [cm³/cm³]
    # derived acidified fine sea-salt surface (ACL)
    aClArea::Float64 = 3.0e-8             # cm²/cm³
    aClRadi::Float64 = 1.2e-5             # cm
    aClVol::Float64  = 1.0e-12            # cm³/cm³
    # sea-salt liquid water [µg/m³] (IsorropAeroH2O units: WaterC = AWATER/18e12/Vol
    # gives mol/L aerosol) — fine (SSA) and coarse (SSC) bins, Gam_NO3 inputs
    AWATER_FINE::Float64   = 2.0e-4
    AWATER_COARSE::Float64 = 2.0e-4
    # stratospheric liquid-aerosol direct-rate lookup KHETI_SLA(i), i = 1..11
    # (enum extended 6 -> 11 with the halide rows, 2026-10-31: 1 N2O5+H2O,
    # 2 N2O5+HCl, 3 ClNO3+H2O, 4 ClNO3+HCl, 5 ClNO3+HBr, 6 BrNO3+H2O,
    # 7 BrNO3+HCl, 8 HOCl+HCl, 9 HOCl+HBr, 10 HOBr+HCl, 11 HOBr+HBr)
    KHETI_SLA::Vector{Float64} = zeros(11)
    # scenario parameters
    gamma_HO2::Float64 = 0.2              # HO2 uptake coefficient [1]
    # halide concentrations [mol/L] (Get_Halide_SsaConc/CldConc)
    Cl_conc_SSA::Float64 = 5.5
    Cl_conc_SSC::Float64 = 5.5
    Br_conc_SSA::Float64 = 0.1
    Br_conc_SSC::Float64 = 0.1
    Br_conc_Cld::Float64 = 1.0e-3
    Cl_conc_Cld::Float64 = 2.0e-3
    # Br in-cloud branch ratios [0-1] (frac_Br_CldA/C/G)
    frac_Br_CldA::Float64 = 0.2
    frac_Br_CldC::Float64 = 0.2
    frac_Br_CldG::Float64 = 0.6
    # ——— P2 halide fields (2026-10-31; the Gam_* template inputs ————————
    # defaults are documented placeholders mirroring the Python test suite's
    # base state; a real scenario sets its own values)
    # H+ inputs of the Schwartz templates [mol/L]: ph >= 2.0 zeroes the Cl⁻
    # path of Gam_ClNO2 (the "pH" parameter is an H+ CONCENTRATION)
    phCloud::Float64 = 1.0e-4
    phSSA1::Float64 = 2.0e-4            # Gam_ClNO2 on ACL/SSA
    phSSA2::Float64 = 3.0e-4            # Gam_ClNO2 on SSC
    H_conc_lCl::Float64 = 5.0e-5        # cloud H+ (Gam_HOBr_Cld / Gam_HOCl_Cld)
    H_conc_SSA::Float64 = 2.0e-4        # Gam_HOBr_Aer / Gam_HOCl_Aer, fine bin
    H_conc_SSC::Float64 = 1.0e-3        # coarse bin
    # aqueous S(IV) [mol/L] (Gam_HOBr_Cld / Gam_HOCl_Cld k terms)
    HSO3_aq::Float64 = 3.0e-6
    SO3_aq::Float64 = 5.0e-8
    TSO3_aq::Float64 = 1.0e-5           # total S(IV) (Gam_HOCl_Cld)
    # post-fold tails of the HOCl SO2 rows [fraction]
    HSO3m::Float64 = 0.7
    SO3mm::Float64 = 0.2
    # Br2_Yield switch ratios (Br⁻/Cl⁻; the 5e-4 threshold switches the
    # cloud/aerosol branch between the fixed hi value and the yield curve)
    Br_over_Cl_Cld::Float64 = 2.0e-3
    Br_over_Cl_SSA::Float64 = 4.0e-4
    Br_over_Cl_SSC::Float64 = 2.0e-3
    # Cl in-cloud branch ratios [0-1] (the ClNO2/ClNO3/HOBr/HOCl cloud rows)
    frac_Cl_CldA::Float64 = 0.35
    frac_Cl_CldC::Float64 = 0.25
    frac_Cl_CldG::Float64 = 0.40
    # SALACL share of the ClNO3 fine-bin channel [fraction]
    frac_SALACL::Float64 = 0.6
    # S(IV)-speciation shares of the HOCl SO2 cloud channel [fraction]
    frac_HSO3_aq::Float64 = 0.8
    frac_SO3_aq::Float64 = 0.3
    # ice surface coverages θ [fraction] (Gam_ClNO3_Ice / Gam_HOBr_Ice /
    # the HOCl+HCl gamIce lin form)
    HCl_theta::Float64 = 0.9
    HBr_theta::Float64 = 0.05
    HNO3_theta::Float64 = 0.4
    # acidified / alkaline sea-salt gating
    f_Acid_SSA::Float64 = 0.3
    f_Acid_SSC::Float64 = 0.4
    SSA_is_Acid::Bool   = true
    SSC_is_Acid::Bool   = false
    f_Alk_SSA::Float64  = 0.25
    f_Alk_SSC::Float64  = 0.35
    SSA_is_Alk::Bool    = true
    SSC_is_Alk::Bool    = false
    # N2O5_InorgOrg organic-coating inputs
    OMOC_POA::Float64  = 1.4              # OM/OC ratio, POA [1]
    OMOC_OPOA::Float64 = 2.2              # OM/OC ratio, OPOA [1]
    # EpoxUptkGamma particle-phase inputs
    H_PLUS::Float64     = 1.0e-3          # H⁺ activity [M]
    NO3_molal::Float64  = 1.0             # mol/kg
    SO4_molal::Float64  = 1.0             # mol/kg
    HSO4_molal::Float64 = 1.0             # mol/kg
    # ——— P3 aqueous fields (2026-10-31; the AQCHEM_SO2 / K_CLD inputs) ————
    # LWC is the IN-CLOUD liquid water content [m³ H₂O/m³ air] the Fortran
    # computes as grid LWC/FC before entering AQCHEM_SO2 (:1063).  Default 0:
    # below the 1e-20 entry gate the WHOLE K_CLD family is structurally off,
    # so a layerless box stays zero-perturbation; an in-cloud scenario sets
    # ~1e-7..1e-6.  FC reuses CldFr; cloud H⁺ reuses phCloud [mol/L].
    LWC::Float64   = 0.0
    P_atm::Float64 = 1.0                  # total pressure [atm] (AQCHEM_SO2's P)
    MnII::Float64  = 0.0                  # dissolved Mn(II) [mol/L]
    FeIII::Float64 = 0.0                  # dissolved Fe(III) [mol/L]
    # prescribed second-order educt concentrations [molec/cm³] (option B,
    # 2026-10-31): the educt species (H2O, SALACL, HCl, …) LEFT the uptake
    # equations at freeze time — GEOS-Chem's box semantics, where the
    # aerosol/halide reservoir is external to the gas-phase ODE, never a
    # debited reactant (a kept-but-prescribed educt would drain the tracer
    # below zero from its zero X_INIT).  geos_het_k folds this concentration
    # into the kIIR1Ltd row constant (second-order rows return the EFFECTIVE
    # first-order rate kII·cE [s⁻¹]); the defaults are documented placeholders
    # — a real scenario sets its own values.
    educt_conc::Dict{String,Float64} = Dict(
        "H2O"    => 2.95e17,   # ≈ 1.2 % mixing ratio (the box driver's H2O X_INIT)
        "SALACL" => 4.0e8,     # fine-mode chloride (the analytic fixture's level)
        "SALCCL" => 4.0e8,     # coarse-mode chloride
        "HCl"    => 2.5e9,     # ≈ 100 pptv marine boundary layer
        "HBr"    => 2.5e7,     # ≈ 1 pptv
        "BrSALA" => 1.0e7,     # fine-mode aerosol bromide, air-equivalent
        "BrSALC" => 1.0e7,     # coarse-mode aerosol bromide
        # sea-salt ALKALINITY (the K_MT educts, environmentalized 2026-10-31):
        # default 0 — below the SulfurAqChem 0.1 molec/cm³ guard the rows are
        # structurally off, so a layerless box stays zero-perturbation.  A
        # marine-boundary-layer scenario sets ~4e8 (fine) / ~1e9 (coarse).
        "SALAAL" => 0.0,
        "SALCAL" => 0.0,
    )
end

_surface(sc::HetScenario, i::Int) =
    i == ACL_IDX ? (sc.aClArea, sc.aClRadi) : (sc.xArea[i], sc.xRadi[i])

# Fortran SafeDiv/Is_SafeDiv (rateLawUtilFuncs.F90:459/:480): the base-2
# exponent-difference guards overflow/underflow — ediff > 1023 or denom == 0
# gives the alternate, ediff < −1020 gives 0.  Fortran EXPONENT(0.0) is 0
# (Julia's exponent(0.0) throws), hence the wrapper.
_fexp(x::Float64) = x == 0.0 ? 0 : exponent(x)

function _safe_div(num::Float64, denom::Float64, alt::Float64)
    ediff = _fexp(num) - _fexp(denom)
    if ediff > 1023 || denom == 0.0
        return alt
    elseif ediff < -1020
        return 0.0
    end
    return num / denom
end

function _is_safe_div(num::Float64, denom::Float64)
    ediff = _fexp(num) - _fexp(denom)
    return !(ediff < -1020 || ediff > 1023 || denom == 0.0)
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 1 — Ars_L1k (rateLawUtilFuncs.F90:77)
# ═════════════════════════════════════════════════════════════════════════════

"""
    ars_l1k(sc, area, radius, gamma, srMw) -> k [s⁻¹]

First-order loss rate on a wet surface (Jacob 2000 resistor model):
`k = area / (radius/Dfkg + 2.749064e-4·srMw/(gamma·√T))` with the gas-phase
diffusion coefficient `Dfkg = (9.45e17/NUMDEN)·√T·√(3.472e-2 + 1/srMw²)`.
γ < 1e-30 or radius < 1e-30 → 0.  srMw = √(MW [g/mol]).
"""
function ars_l1k(sc::HetScenario, area::Float64, radius::Float64,
                 gamma::Float64, srMw::Float64)
    (gamma < 1.0e-30 || radius < 1.0e-30) && return 0.0
    dfkg = (9.45e17 / sc.NUMDEN) * sqrt(sc.T) *
           sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    return area / (radius / dfkg + 2.749064e-4 * srMw / (gamma * sqrt(sc.T)))
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 1b — kIIR1Ltd (rateLawUtilFuncs.F90:98), the `second-order` flag
# ═════════════════════════════════════════════════════════════════════════════

"""
    kiir1_ltd(concGas, concEduct, kI) -> kII [cm³/molec/s]

`kIIR1Ltd` — turn a 1st-order uptake kI into the 2nd-order row constant with
the gas reactant limiting and the educt "abundant":  concEduct < 1 → 0;
kII = kI/concEduct, floored so neither reactant's lifetime drops under
HET_MIN_LIFE (1e-3 s).
"""
function kiir1_ltd(concGas::Float64, concEduct::Float64, kI::Float64)
    concEduct < 1.0 && return 0.0
    _is_safe_div(concGas * kI, concEduct) || return 0.0
    kIGas = kI
    kIEduct = kIGas * concGas / concEduct
    kII = kIGas / concEduct
    if kIGas > 0.0
        # the Fortran divides DIRECTLY (IEEE: 1/0.0 = +Inf, no exception):
        # zero gas makes kIEduct 0 → lifeB = Inf → both lifetime floors are
        # false and kII keeps kI/concEduct.  A 0-valued SafeDiv alternate
        # would instead trip the educt floor — the gas_zero divergence found
        # with the K_MT port (2026-10-31; flux-invisible, k-visible).
        # Both floor branches divide by values > 0 when they fire (concEduct
        # ≥ 1; lifeB < HET_MIN_LIFE with kI > 0 forces concGas > 0).
        lifeA = 1.0 / kIGas
        lifeB = 1.0 / kIEduct
        if lifeA < lifeB && lifeA < HET_MIN_LIFE
            kII = HET_MIN_RATE / concEduct
        elseif lifeB < HET_MIN_LIFE
            kII = HET_MIN_RATE / concGas
        end
    end
    return kII
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 2 — CloudHet (rateLawUtilFuncs.F90:142)
# ═════════════════════════════════════════════════════════════════════════════

_safe_div(a::Float64, b::Float64, alt::Float64) = b == 0.0 ? alt : a / b

"""
    cloud_het(sc, srMw, gamLiq, gamIce, brLiq, brIce) -> kHet [s⁻¹]

Entrainment-limited grid-average cloud uptake (Holmes et al. 2019): in-cloud
loss frequencies kI (liquid + ice, in-cloud area = aLiq/CldFr resp. aIce/CldFr)
diluted into the grid through the exact expression
`kHet = kI·branch/(1 + 1/xx)`, `xx = (ff−kk−1)/2 + √(1+ff²+kk²+2ff+2kk−2ff·kk)/2`,
kk = kI·tauc (tauc = 3600 s), ff = min(CldFr/ClearFr, 1e30).  CldFr < 1e-4 or
aLiq+aIce ≤ 0 → 0; zero branch (brLiq=brIce=0 or both areas zero) → 0.
"""
function cloud_het(sc::HetScenario, srMw::Float64, gamLiq::Float64,
                   gamIce::Float64, brLiq::Float64, brIce::Float64)
    (sc.CldFr < 1.0e-4 || sc.aLiq + sc.aIce <= 0.0) && return 0.0
    kI = 0.0; kIb = 0.0
    if brLiq > 0.0
        area = _safe_div(sc.aLiq, sc.CldFr, 0.0)
        if area > 0.0
            ktmp = ars_l1k(sc, area, sc.rLiq, gamLiq, srMw)
            kI += ktmp; kIb += ktmp * brLiq
        end
    end
    if brIce > 0.0
        area = _safe_div(sc.aIce, sc.CldFr, 0.0)
        if area > 0.0
            ktmp = ars_l1k(sc, area, sc.rIce, gamIce, srMw)
            kI += ktmp; kIb += ktmp * brIce
        end
    end
    branch = _safe_div(kIb, kI, 0.0)
    (!(branch > 0.0)) && return 0.0
    kk = kI * 3600.0
    ff = min(_safe_div(sc.CldFr, sc.ClearFr, 1.0e30), 1.0e30)
    xx = (ff - kk - 1.0) / 2.0 +
         sqrt(1.0 + ff * ff + kk * kk + 2.0 * ff + 2.0 * kk - 2.0 * ff * kk) / 2.0
    xx = max(xx, 0.0)
    kHet = kI / (1.0 + _safe_div(1.0, xx, 1.0e30))
    return kHet * branch
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 3 — reactive gammas
# ═════════════════════════════════════════════════════════════════════════════

"coth(x) = (1+exp(−2x))/(1−exp(−2x)) — rateLawUtilFuncs.F90:419."
_coth(x::Float64) = ((y = exp(-2.0 * x); (1.0 + y) / (1.0 - y)))

"ReactoDiff_Corr(radius, l) (rateLawUtilFuncs.F90:434): COTH(x)−1/x for
x = radius/l, with the x>1000 → 1 and x<0.1 → x/3 short-circuits."
function _reactodiff_corr(radius::Float64, l::Float64)
    x = radius / l
    x > 1000.0 && return 1.0
    x < 0.1 && return x / 3.0
    return _coth(x) - 1.0 / x
end

"""
    gam_no3(sc, aArea, aRadi, aWater, c_x, mw) -> gamma [1]

`Gam_NO3` (fullchem_RateLawFuncs.F90:2982) — Schwartz bulk reactive uptake of
NO3 on salts/water: `γ = 1/(1/α + 1/gb)` with α = 1.3e-2, gb = 4RT·H_X·l_r·
k_tot/cavg · corr.  Inputs: aArea [cm²/cm³], aRadi [cm], aWater [µg/m³],
c_x = halide concentration [mol/L], mw = NO3 MW [g/mol].
"""
function gam_no3(sc::HetScenario, aArea::Float64, aRadi::Float64,
                 aWater::Float64, c_x::Float64, mw::Float64)
    vol = aArea * aRadi * 1.0e-3 / 3.0                 # L/cm³ air
    waterc = aWater / 18.0e12 / vol                    # mol/L aerosol
    m_x = mw * 1.0e-3                                  # kg/mol
    cavg = sqrt(8.0 * RSTARG * sc.T / (pi * m_x)) * 1.0e2   # cm/s
    k_tot = 2.76e6 * c_x + 23.0 * waterc
    gamma = 0.0
    if k_tot > 0.0
        h_x = 0.6 * CON_ATM_BAR                        # M/bar
        l_r = sqrt(1.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(aRadi, l_r)
        gamma = 1.0 / (1.0 / 1.3e-2 + 1.0 / gb)
    end
    return gamma
end

"""
    gam_o3_br(sc, radius, c_br, c_o3, mw) -> gamma [1]

`Gamma_O3_Br` (fullchem_RateLawFuncs.F90:3198) — O3 + Br⁻ surface + bulk
uptake: `γ = gs + gb`; gs is the Langmuir-Hinshelwood surface term
`4·k_s·[Br⁻_surf]·K_lang·N_max/(cavg·(1+K_lang·[O3]))`, gb the bulk term
`4RT·H(O3)(T)·l_r·k_b(T)·[Br⁻]/cavg · corr`.  c_br [mol/L], c_o3 gas
concentration [molec/cm³], radius [cm], mw = O3 MW [g/mol].  c_br ≤ 0 → 0.
"""
function gam_o3_br(sc::HetScenario, radius::Float64, c_br::Float64,
                   c_o3::Float64, mw::Float64)
    (!(c_br > 0.0)) && return 0.0
    k0_o3 = 1.1e-2 * CON_ATM_BAR                       # M/bar (Henry)
    h_x = k0_o3 * exp(2300.0 * (1.0 / sc.T - INV_T298))
    m_x = mw * 1.0e-3
    cavg = sqrt(8.0 * RSTARG * sc.T / (pi * m_x)) * 100.0
    nmax = 3.0e14                                      # /cm²
    klangc = 1.0e-13                                   # cm³
    k_s = 1.0e-16                                      # cm²/s
    c_br_surf = min(3.41e14 * c_br, nmax)              # /cm²
    gs = 4.0 * k_s * c_br_surf * klangc * nmax /
         (cavg * (1.0 + klangc * c_o3))
    k_b = 6.3e8 * exp(-4.45e3 / sc.T)                  # M⁻¹ s⁻¹
    d_l = 8.9e-6                                       # cm²/s
    l_r = sqrt(d_l / (k_b * c_br))
    gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_b * c_br / cavg
    gb *= _reactodiff_corr(radius, l_r)
    return gb + gs
end

"""
    gam_epox(sc, srMw, do_scale) -> gamma [1]

`EpoxUptkGamma` (fullchem_RateLawFuncs.F90:3305, Gaston et al. 2014) —
3-resistance IEPOX uptake on tropospheric sulfate:
`γ = 1/(val1 + val2 + val3)` with val1 the gas-phase diffusion term, val2 =
1/α (α = 0.1), val3 the particle-phase reaction term; zero unless
kPart ≥ 1e-8.  `do_scale` divides γ by 30 when H⁺ > 8e-5 (Riedel 2015 —
true only for HMML rows).  Reads sulfate area/radius from the scenario.
"""
function gam_epox(sc::HetScenario, srMw::Float64, do_scale::Bool)
    sul = _SURF_IDX["SUL"]
    k_hplus, k_nuc, k_hso4 = 3.6e-2, 2.0e-4, 7.3e-4
    hstar = 1.7e7                                      # M/atm
    diff_n2o5 = 1.0e-1                                 # cm²/s
    macoeff = 1.0e-1
    aervol = sc.xArea[sul] * sc.xRadi[sul] / 3.0       # cm³/cm³
    xmms = sqrt(2.117e8 * sc.T / (srMw * srMw))        # cm/s
    kpart = k_hplus * sc.H_PLUS +
            k_nuc * sc.H_PLUS * (sc.NO3_molal + sc.SO4_molal) +
            k_hso4 * sc.HSO4_molal
    val1 = sc.xRadi[sul] * xmms / (4.0 * diff_n2o5)
    val2 = 1.0 / macoeff
    valtmp = 0.0
    if sc.xArea[sul] > 0.0 && xmms > 0.0
        valtmp = 4.0 * RGASLATM * sc.T * aervol * hstar * kpart /
                 (sc.xArea[sul] * xmms)
    end
    val3 = valtmp > 0.0 ? 1.0 / valtmp : 0.0
    gamma = 0.0
    kpart >= 1.0e-8 && (gamma = 1.0 / (val1 + val2 + val3))
    gamma < 0.0 && (gamma = 0.0)
    do_scale && sc.H_PLUS > 8.0e-5 && (gamma = gamma / 30.0)
    return gamma
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 4 — N2O5_InorgOrg (fullchem_RateLawFuncs.F90:2697) + ClNO2_BT (:2852)
# ═════════════════════════════════════════════════════════════════════════════

"""
    n2o5_inorgorg(sc, geometry, c_nit, c_cl, mw) -> (gamma, Y_ClNO2, Rp, SA)

`N2O5_InorgOrg` (Bertram & Thornton 2009 core + McDuffie 2018 organic
coating).  `geometry = "SNA_ORG"` reads the inorganic core from the ACL
surface (aClVol, aClRadi) with the ORC coating; `"SSC"` uses the coarse
sea-salt bin wet (xVol/xH2O/xRadi of SSC).  c_nit/c_cl are the aerosol
nitrate / educt-chloride gas concentrations [molec/cm³] (C(ind_NIT)/
C(ind_SALACL) resp. C(ind_NITs)/C(ind_SALCCL), fixed by the geometry).
Returns γ, the ClNO2 yield Y_ClNO2, the particle radius Rp [cm], and the
total surface area SA [cm²/cm³].
"""
function n2o5_inorgorg(sc::HetScenario, geometry::String, c_nit::Float64,
                       c_cl::Float64, mw::Float64)
    kh, k3k2b, beta, delta = 5.1e1, 4.0e-2, 1.15e6, 1.3e-1
    haq, daq = 5.0e3, 1.0e-9               # mol/m³/atm, m²/s (Antilla/Riemer)
    one_third = 1.0 / 3.0
    if geometry == "SNA_ORG"
        vol_inorg, vol_org = sc.aClVol, sc.xVol[_SURF_IDX["ORC"]]
        h2o_inorg, h2o_org = sc.xH2O[_SURF_IDX["SUL"]], sc.xH2O[_SURF_IDX["ORC"]]
        rcore = sc.aClRadi
    elseif geometry == "SSC"
        vol_inorg, vol_org = sc.xVol[_SURF_IDX["SSC"]], 0.0
        h2o_inorg, h2o_org = sc.xH2O[_SURF_IDX["SSC"]], 0.0
        rcore = sc.xRadi[_SURF_IDX["SSC"]]
    else
        error("geos_het_rates: n2o5_inorgorg: unknown geometry \"", geometry, "\"")
    end
    vol_total = vol_inorg + vol_org
    h2o_total = h2o_inorg + h2o_org
    vol_ratio_dry = _safe_div(max(vol_inorg - h2o_inorg, 0.0),
                              max(vol_total - h2o_total, 0.0), 0.0)
    rp = _safe_div(rcore, vol_ratio_dry^one_third, rcore)
    l = rp - rcore                                       # coating thickness
    m_n2o5 = mw * 1.0e-3                                 # kg/mol
    speed = sqrt(8.0 * RSTARG * sc.T / (pi * m_n2o5))    # m/s
    m_h2o = h2o_total / 18.0 / vol_total * 1000.0        # mol/L
    m_nit = c_nit / vol_total / AVO * 1000.0             # mol/L
    m_cl  = c_cl / vol_total / AVO * 1000.0              # mol/L
    # organic shell (McDuffie 2018): eps from the O:C ratio + RH
    ocratio = ((sc.OMOC_POA + sc.OMOC_OPOA) / 2.0 - 1.17) / 1.29
    eps = 1.5e-1 * ocratio + 1.6e-3 * sc.RELHUM
    if l <= 0.0
        gamma_coat = 0.0
    else
        gamma_coat = (4.0 * RGASLATM * sc.T * 1.0e-3 * eps * haq * daq *
                      rcore / 100.0) / (speed * l / 100.0 * rp / 100.0)
    end
    sa = 3.0 * vol_total / rp                            # cm²/cm³
    # inorganic core (Bertram & Thornton 2009, McDuffie 2018 fit)
    if m_h2o < 0.1
        gamma_core = 0.005
    else
        speed *= 1.0e2                                  # cm/s
        a_fac = min((4.0 * vol_total) / (speed * sa) * kh, 3.2e-8)
        k2f = delta * m_h2o < 1.0e-2 ? beta * (delta * m_h2o) :
                                        beta * (1.0 - exp(-delta * m_h2o))
        gamma_core = a_fac * k2f *
            (1.0 - 1.0 / (1.0 + _safe_div(k3k2b * m_h2o, m_nit, 1.0e30)))
    end
    # resistances in series; γ = 0 if the core blocks and a coat exists
    if gamma_coat <= 0.0
        gamma = gamma_core
    elseif gamma_core <= 0.0
        gamma = 0.0
    else
        gamma = 1.0 / (1.0 / gamma_core + 1.0 / gamma_coat)
    end
    # ClNO2 yield (Bertram & Thornton 2009)
    k2k3 = 1.0 / 4.5e2
    if m_h2o < 0.1
        y_clno2 = m_cl > 1.0e-3 ? 1.0 : 0.0
    else
        y_clno2 = 1.0 / (1.0 + k2k3 * _safe_div(m_h2o, m_cl, 1.0e30))
    end
    return gamma, y_clno2, rp, sa
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 5 — the Schwartz-γ halide templates (P2, 2026-10-31)
# fullchem_RateLawFuncs.F90 :868-2542.  All share the reactive-uptake
# resistor γ = 1/(1/α + 1/gb), gb = 4·R_LBAR·T·H_X·l_r·k_tot/cavg · corr;
# several return BRANCH OUTPUTS (halide/S(IV) shares of k_tot) that the
# branch grammar multiplies into the row.  The Fortran's un-guarded 0/0
# branch shares are folded with _safe_div(·,·,0) here — float-equivalent
# because γ = 0 zeroes the term downstream (ars guard / cloud gate).
# ═════════════════════════════════════════════════════════════════════════════

"Thermal speed [cm/s] for MW [g/mol] at T [K] — the EIGHT_RSTARG_T idiom."
_cavg(mw::Float64, T::Float64) =
    sqrt(8.0 * RSTARG * T / (pi * (mw * 1.0e-3))) * 100.0

"""
    br2_yield(br_over_cl) -> Y [1]

`Br2_Yield` (fullchem_RateLawFuncs.F90:1490): `Y = clamp(0.41·log10(r) +
2.25, 0, 0.9)`, Y = 0 at r ≤ 0.  The call sites switch on r vs 5e-4: above,
the branch is a fixed hi value (0.9/0.1); at or below, the yield curve (or
1−Y for the 1-minus form).
"""
br2_yield(br_over_cl::Float64) =
    br_over_cl > 0.0 ? clamp(0.41 * log10(br_over_cl) + 2.25, 0.0, 0.9) : 0.0

"""
    gam_clno2(sc, radius, ph, c_cl, c_br) -> (γ, brCl, brBr)

`Gam_ClNO2` (:868) — ClNO2 + Br⁻/Cl⁻ reactive uptake on sea salt/cloud.  The
"pH" input is an H⁺ concentration [mol/L]: `ph >= 2.0` ZEROES the Cl⁻ path.
k_tot = 0 → all outputs 0.
"""
function gam_clno2(sc::HetScenario, radius::Float64, ph::Float64,
                   c_cl::Float64, c_br::Float64)
    cavg = _cavg(81.45, sc.T)                       # MW(ClNO2) [g/mol]
    h_x = 4.5e-2 * CON_ATM_BAR                      # Henry [M/bar]
    k_cl = ph >= 2.0 ? 0.0 : 1.0e7 * c_cl
    k_br = (1.01e-1 / (h_x * h_x * 1.0e-5)) * c_br
    k_tot = k_cl + k_br
    (gamma, br_cl, br_br) = (0.0, 0.0, 0.0)
    if k_tot > 0.0
        l_r = sqrt(1.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(radius, l_r)
        gamma = 1.0 / (1.0 / 0.01 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_br = k_br / k_tot
    end
    return gamma, br_cl, br_br
end

"""
    gam_clno3_aer(sc, c_br) -> (γ, brBr)

`Gam_ClNO3_Aer` (:1095) — liquid ClNO3 on sea salt: k_tot = 1.2e5² + 1e12·[Br⁻]
(always > 0), NO ReactoDiff_Corr (radius-free).
"""
function gam_clno3_aer(sc::HetScenario, c_br::Float64)
    cavg = _cavg(97.45, sc.T)
    k_br = 1.0e12 * c_br
    k_tot = 1.2e5^2 + k_br
    gb = 4.0 * R_LBAR * sc.T * sqrt(k_tot * 5.0e-6) / cavg
    gamma = 1.0 / (1.0 / 0.108 + 1.0 / gb)
    return gamma, k_br / k_tot
end

"""
    gam_clno3_ice(sc) -> (γ, brHCl, brHBr, brH2O)

`Gam_ClNO3_Ice` (:1135) — ClNO3 on ice, θ coverages from the scenario
(HCl/HBr/HNO3_theta).  NO k_tot guard (γ = g1+g2+g3 > 0 always; the
Fortran's `1.0/0.5` is 2 — the "twenty" comment there is wrong).
"""
function gam_clno3_ice(sc::HetScenario)
    cavg = _cavg(97.45, sc.T)
    g1 = 0.24 * sc.HCl_theta
    g2 = 0.56 * sc.HBr_theta
    h2os = 1.0e15 - 3.0 * 2.7e14 * sc.HNO3_theta
    kks = 4.0 * 5.2e-17 * exp(2032.0 / sc.T)
    g3 = 1.0 / (2.0 + cavg / (kks * h2os))
    gamma = g1 + g2 + g3
    return gamma, g1 / gamma, g2 / gamma, g3 / gamma
end

"""
    gam_hobr_aer(sc, radius, hp, c_cl, c_br) -> γ

`Gam_HOBr_Aer` (:1505) — HOBr on acidified sea salt; H⁺ double-clamped
(Hp1 ∈ [1e-9,1e-6], Hp2 ∈ [1e-6,1e-2] — the HOBr+Cl⁻ and HOBr+Br⁻ paths
probe different pH windows).  Henry: 1.3e3·exp(4000·(1/T − 1/298)).  k_tot
= 0 → 0.
"""
function gam_hobr_aer(sc::HetScenario, radius::Float64, hp::Float64,
                      c_cl::Float64, c_br::Float64)
    h_x = (1.3e3 * CON_ATM_BAR) * exp(4000.0 * (1.0 / sc.T - INV_T298))
    cavg = _cavg(96.91, sc.T)
    hp1 = clamp(hp, 1.0e-9, 1.0e-6)
    hp2 = clamp(hp, 1.0e-6, 1.0e-2)
    k_cl = 2.3e10 * c_cl * hp1
    k_br = 1.6e10 * c_br * hp2
    k_tot = k_cl + k_br
    gamma = 0.0
    if k_tot > 0.0
        l_r = sqrt(1.4e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(radius, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    end
    return gamma
end

"""
    gam_hobr_cld(sc) -> (γ, k_cl, k_br, k_hso3, k_so3, k_tot)

`Gam_HOBr_Cld` (:1553) — HOBr in cloud: halide + S(IV) reactive uptake over
the cloud liquid radius (rLiq).  The raw k terms come back for the branch
grammar (brHalide = (k_Cl+k_Br)/k_tot etc., safe-divided by the caller).
"""
function gam_hobr_cld(sc::HetScenario)
    h_x = (1.3e3 * CON_ATM_BAR) * exp(4000.0 * (1.0 / sc.T - INV_T298))
    cavg = _cavg(96.91, sc.T)
    hp1 = clamp(sc.H_conc_lCl, 1.0e-9, 1.0e-6)
    hp2 = clamp(sc.H_conc_lCl, 1.0e-6, 1.0e-2)
    k_cl = 2.3e10 * sc.Cl_conc_Cld * hp1
    k_br = 1.6e10 * sc.Br_conc_Cld * hp2
    k_hso3 = 2.6e7 * sc.HSO3_aq
    k_so3 = 5.0e9 * sc.SO3_aq
    k_tot = k_cl + k_br + k_hso3 + k_so3
    gamma = 0.0
    if k_tot > 0.0
        l_r = sqrt(1.4e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(sc.rLiq, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    end
    return gamma, k_cl, k_br, k_hso3, k_so3, k_tot
end

"""
    gam_hobr_ice(sc) -> (γ, brHCl, brHBr)

`Gam_HOBr_Ice` (:1607) — HOBr on ice: γ = 0.25·θ(HCl) +
4.8e-4·exp(1240/T)·θ(HBr); branches guarded by γ > 0.
"""
function gam_hobr_ice(sc::HetScenario)
    g_hcl = 0.25 * sc.HCl_theta
    g_hbr = 4.8e-4 * exp(1240.0 / sc.T) * sc.HBr_theta
    gamma = g_hcl + g_hbr
    gamma > 0.0 || return 0.0, 0.0, 0.0
    return gamma, g_hcl / gamma, g_hbr / gamma
end

"""
    gam_hocl_cld(sc) -> (γ, brCl, brSO3)

`Gam_HOCl_Cld` (:2072) — HOCl in cloud: Cl⁻ (k = 1.5e4·H⁺·[Cl⁻], the Fortran
spells the field H_Conc_LCL) + S(IV) (k = 2.8e5·[TSO3]) over rLiq.  Henry:
6.5e2·exp(5900·(1/T − 1/298)).  k_tot = 0 → all outputs 0.
"""
function gam_hocl_cld(sc::HetScenario)
    k_cl = 1.5e4 * sc.H_conc_lCl * sc.Cl_conc_Cld
    k_so3 = 2.8e5 * sc.TSO3_aq
    k_tot = k_cl + k_so3
    (gamma, br_cl, br_so3) = (0.0, 0.0, 0.0)
    if k_tot > 0.0
        cavg = _cavg(52.45, sc.T)
        h_x = (6.5e2 * CON_ATM_BAR) * exp(5900.0 * (1.0 / sc.T - INV_T298))
        l_r = sqrt(2.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(sc.rLiq, l_r)
        gamma = 1.0 / (1.0 / 0.8 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_so3 = k_so3 / k_tot
    end
    return gamma, br_cl, br_so3
end

"""
    gam_hocl_aer(sc, radius, hp, c_cl) -> γ

`Gam_HOCl_Aer` (:2119) — HOCl on acidified sea salt: the K_TER·hp·cl form of
gam_hocl_cld with its own l_r (no guard — c_cl ≤ 0 returns 0 EARLY).
"""
function gam_hocl_aer(sc::HetScenario, radius::Float64, hp::Float64,
                      c_cl::Float64)
    c_cl > 0.0 || return 0.0
    cavg = _cavg(52.45, sc.T)
    h_x = (6.5e2 * CON_ATM_BAR) * exp(5900.0 * (1.0 / sc.T - INV_T298))
    k_ter = 1.5e4
    l_r = sqrt(2.0e-5 / (k_ter * hp * c_cl))
    gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_ter * hp * c_cl / cavg
    gb *= _reactodiff_corr(radius, l_r)
    return 1.0 / (1.0 / 0.8 + 1.0 / gb)
end

# ═════════════════════════════════════════════════════════════════════════════
# Gamma forms
# ═════════════════════════════════════════════════════════════════════════════

"""
    GammaSpec(kind, p, field, radius_field, water_field, do_scale, scale,
              in_fields)

One γ form, parsed from the YAML dict (contract in het_uptake.py /
het_halide.py).  `kind` ∈ :const, :Texp, :T2, :Tlin, :tlinnomax, :daynight,
:rh, :rhstep, :icenat, :ref, :lin, :gam_no3, :gam_o3_br, :epox, :gam_clno2,
:gam_clno3a, :gam_clno3i, :gam_hobr_a, :gam_hobr_c, :gam_hobr_i, :gam_hocl_c,
:gam_hocl_a; `p` the kind's Float64 parameters (unused slots 0); `field` the
scenario-field name for :ref/:lin and the bulk-concentration field for the
kernels; `radius_field`/`water_field` kernel inputs (:none when absent);
`do_scale` the epox HMML flag; `scale` the gam-no3 multiplier; `in_fields`
the P2 Schwartz-template inputs (ph/hp, cl, br — :none slots unused).
"""
struct GammaSpec
    kind::Symbol
    p::NTuple{4,Float64}
    field::Symbol
    radius_field::Symbol
    water_field::Symbol
    do_scale::Bool
    scale::Float64
    in_fields::NTuple{3,Symbol}
end

GammaSpec(kind::Symbol, p::NTuple{4,Float64}, field::Symbol,
          radius_field::Symbol, water_field::Symbol, do_scale::Bool,
          scale::Float64) =
    GammaSpec(kind, p, field, radius_field, water_field, do_scale, scale,
              (:none, :none, :none))

GammaSpec(kind::Symbol, p::NTuple{4,Float64}=ntuple(_ -> 0.0, 4)) =
    GammaSpec(kind, p, :none, :none, :none, false, 1.0)

# the Schwartz templates' branch outputs — NamedTuples keyed by the branch
# grammar's {"out": name} (empty for every non-template kind)
const _NO_OUT = NamedTuple()

"""γ evaluated at the scenario, for a surface with (area, radius) [CGS] →
 `(value, outputs)`; `c` is the species-concentration dict (molec/cm³) the
 kernels read (O3).  `outputs` carries the template branch shares (brCl,
 brBr, …) the branch grammar multiplies into the row."""
function eval_gamma(g::GammaSpec, sc::HetScenario, c, mw::Float64,
                    area::Float64, radius::Float64)
    if g.kind === :const
        return g.p[1], _NO_OUT
    elseif g.kind === :Texp
        return g.p[1] * exp(g.p[2] / sc.T), _NO_OUT
    elseif g.kind === :T2
        return g.p[1] * exp(g.p[2] + g.p[3] / sc.T + g.p[4] / sc.T^2), _NO_OUT
    elseif g.kind === :Tlin
        return max(g.p[1] * sc.T + g.p[2], 0.0), _NO_OUT
    elseif g.kind === :tlinnomax
        # NO max(·,0) clamp: BrNO3's Deiber 2004 form goes negative at
        # stratospheric T — the ars_l1k γ < 1e-30 guard does the zeroing
        return g.p[1] * sc.T + g.p[2], _NO_OUT
    elseif g.kind === :daynight
        return (sc.SUNCOS > 0.0 ? g.p[1] : g.p[2]), _NO_OUT
    elseif g.kind === :rh
        rh = sc.RELHUM
        rh <= g.p[1] && return g.p[2], _NO_OUT
        rh >= g.p[3] && return g.p[4], _NO_OUT
        return g.p[2] + (g.p[4] - g.p[2]) * (rh - g.p[1]) / (g.p[3] - g.p[1]),
               _NO_OUT
    elseif g.kind === :rhstep
        return (sc.RELHUM < g.p[1] ? g.p[2] : g.p[3]), _NO_OUT
    elseif g.kind === :icenat
        return (sc.natSurface ? g.p[2] : g.p[1]), _NO_OUT
    elseif g.kind === :ref
        return getproperty(sc, g.field), _NO_OUT
    elseif g.kind === :lin
        return g.p[1] * getproperty(sc, g.field), _NO_OUT
    elseif g.kind === :gam_no3
        water = getproperty(sc, g.water_field)
        return gam_no3(sc, area, radius, water, getproperty(sc, g.field), mw) *
               g.scale, _NO_OUT
    elseif g.kind === :gam_o3_br
        radius = g.radius_field === :none ? radius : getproperty(sc, g.radius_field)
        return gam_o3_br(sc, radius, getproperty(sc, g.field),
                         get(c, "O3", 0.0), mw), _NO_OUT
    elseif g.kind === :epox
        return gam_epox(sc, sqrt(mw), g.do_scale), _NO_OUT
    elseif g.kind === :gam_clno2
        f1, f2, f3 = g.in_fields
        gam, br_cl, br_br = gam_clno2(sc, radius, getproperty(sc, f1),
                                      getproperty(sc, f2), getproperty(sc, f3))
        return gam, (brCl = br_cl, brBr = br_br)
    elseif g.kind === :gam_clno3a
        gam, br_br = gam_clno3_aer(sc, getproperty(sc, g.in_fields[1]))
        return gam, (brBr = br_br,)
    elseif g.kind === :gam_clno3i
        gam, b1, b2, b3 = gam_clno3_ice(sc)
        return gam, (brHCl = b1, brHBr = b2, brH2O = b3)
    elseif g.kind === :gam_hobr_a
        f1, f2, f3 = g.in_fields
        return gam_hobr_aer(sc, radius, getproperty(sc, f1),
                            getproperty(sc, f2), getproperty(sc, f3)), _NO_OUT
    elseif g.kind === :gam_hobr_c
        gam, k_cl, k_br, k_hso3, k_so3, k_tot = gam_hobr_cld(sc)
        return gam, (brHalide = _safe_div(k_cl + k_br, k_tot, 0.0),
                     brHSO3 = _safe_div(k_hso3, k_tot, 0.0),
                     brSO3 = _safe_div(k_so3, k_tot, 0.0))
    elseif g.kind === :gam_hobr_i
        gam, b1, b2 = gam_hobr_ice(sc)
        return gam, (brHCl = b1, brHBr = b2)
    elseif g.kind === :gam_hocl_c
        gam, br_cl, br_so3 = gam_hocl_cld(sc)
        return gam, (brCl = br_cl, brSO3 = br_so3)
    elseif g.kind === :gam_hocl_a
        f1, f2, _ = g.in_fields
        return gam_hocl_aer(sc, radius, getproperty(sc, f1),
                            getproperty(sc, f2)), _NO_OUT
    end
    error("geos_het_rates: unhandled gamma kind ", g.kind)
end

# ═════════════════════════════════════════════════════════════════════════════
# Branch grammar (P2, 2026-10-31) — the halide rows' channel selector
# ═════════════════════════════════════════════════════════════════════════════

"""
    HetBranch — the `branch` grammar tree

`<number>` → BrConst, `<Float64-field>` → BrField, `{"out": name}` → BrOut
(the γ template's own branch output — brCl/brBr/brHCl/…), `{"1-minus": s}` →
Br1Minus, `{"mul": [s…]}` → BrMul, `{"br2-yield": {ratio, hi, form}}` →
BrBr2Yield (the Br2_Yield switch: ratio ≤ 5e-4 takes the yield curve — or
1−Y for form = "1-minus-yield" — else the fixed `hi`).  Every form reads
ONLY scenario state, so branch values resolve per refresh tick like the
branchy γs.
"""
abstract type HetBranch end

struct BrConst <: HetBranch
    v::Float64
end
struct BrField <: HetBranch
    field::Symbol            # a scenario Float64 field
end
struct BrOut <: HetBranch
    out::Symbol              # the γ template's branch-output name
end
struct Br1Minus <: HetBranch
    inner::HetBranch
end
struct BrMul <: HetBranch
    parts::Vector{HetBranch}
end
struct BrBr2Yield <: HetBranch
    ratio_field::Symbol      # Br_over_Cl_* scenario field
    hi::Float64
    minus::Bool              # form = "1-minus-yield"
end

_eval_branch(b::BrConst, sc::HetScenario, outs) = b.v
_eval_branch(b::BrField, sc::HetScenario, outs) = getproperty(sc, b.field)
function _eval_branch(b::BrOut, sc::HetScenario, outs::NamedTuple)
    haskey(outs, b.out) || error(
        "geos_het_rates: branch output \"", b.out, "\" not produced by this ",
        "gamma form (outputs: ", keys(outs), ")")
    return getindex(outs, b.out)
end
_eval_branch(b::Br1Minus, sc::HetScenario, outs) =
    1.0 - _eval_branch(b.inner, sc, outs)
_eval_branch(b::BrMul, sc::HetScenario, outs) =
    prod(_eval_branch(p, sc, outs) for p in b.parts)
function _eval_branch(b::BrBr2Yield, sc::HetScenario, outs)
    r = getproperty(sc, b.ratio_field)
    if r <= 5.0e-4
        y = br2_yield(r)
        return b.minus ? 1.0 - y : y
    end
    return b.hi
end

# ═════════════════════════════════════════════════════════════════════════════
# Terms
# ═════════════════════════════════════════════════════════════════════════════

abstract type HetTerm end

"Aerosol-surface term: Σ_S Ars_L1k(xArea(S)·[ClearFr]·[scale-field], xRadi(S),
γ, srMw) · branch, or the direct-rate lookup Σ_S xArea(S)·KHETI_SLA(kheti).
ACL = bin 15 (aClArea/aClRadi)."
struct HetSurfaceTerm <: HetTerm
    surfaces::Vector{Int}
    gamma::GammaSpec
    clear::Bool
    scale_field::Symbol    # :none or a scenario Float64 field
    gate_field::Symbol     # :none, "trop"/"strat", or a scenario Bool field
    kheti::Int             # 0 = none, else KHETI_SLA index (1..11)
    branch::HetBranch      # P2 channel selector (BrConst(1) on uptake rows)
end

HetSurfaceTerm(surfaces, gamma, clear, scale_field, gate_field, kheti) =
    HetSurfaceTerm(surfaces, gamma, clear, scale_field, gate_field, kheti,
                   BrConst(1.0))

"Cloud term: CloudHet(sc, srMw, γ_liq, γ_ice, br_liq, br_ice) with branch
ratios as numbers, scenario fields, or grammar trees; optional regime gate."
struct HetCloudTerm <: HetTerm
    gamLiq::GammaSpec
    gamIce::GammaSpec
    brLiq::HetBranch
    brIce::HetBranch
    gate_field::Symbol      # :none, "trop"/"strat", or a Bool field (P2)
end

HetCloudTerm(gamLiq, gamIce, brLiq, brIce) =
    HetCloudTerm(gamLiq, gamIce, brLiq, brIce, :none)

"N2O5 coating term: k_tmp·(1−y·Y_ClNO2) [mode=\"hno3\"] or k_tmp·y·Y_ClNO2
[mode=\"clno2\"], k_tmp = Ars_L1k([ClearFr·]SA, Rp, γ, srMw) over the
N2O5_InorgOrg reactor of the given geometry."
struct HetN2O5Term <: HetTerm
    geometry::String       # "SNA_ORG" | "SSC"
    mode::String           # "hno3" | "clno2"
    y_scale::Float64
    clear::Bool
end

"Per-term gate: :trop on unless stratBox, :strat off unless stratBox, a Bool
scenario field read directly, :none always on."
function _term_gate_on(gate::Symbol, sc::HetScenario)
    gate === :none && return true
    gate === :trop && return !sc.stratBox
    gate === :strat && return sc.stratBox
    return getproperty(sc, gate)::Bool
end

function _term_k(t::HetSurfaceTerm, sc::HetScenario, c, mw::Float64)
    # gate FIRST (the reference semantics): the strat rows gate their kheti
    # lookups too (ClNO3uptkByHCl kheti 4 gate strat, …)
    _term_gate_on(t.gate_field, sc) || return 0.0
    t.kheti > 0 && return sum(sc.xArea[i] * sc.KHETI_SLA[t.kheti] for i in t.surfaces)
    area_scale = t.clear ? sc.ClearFr : 1.0
    t.scale_field !== :none && (area_scale *= getproperty(sc, t.scale_field))
    k = 0.0
    outs = _NO_OUT
    for i in t.surfaces
        area, radius = _surface(sc, i)
        gamma, outs = eval_gamma(t.gamma, sc, c, mw, area, radius)
        k += ars_l1k(sc, area * area_scale, radius, gamma, sqrt(mw))
    end
    return k * _eval_branch(t.branch, sc, outs)
end

function _term_k(t::HetCloudTerm, sc::HetScenario, c, mw::Float64)
    _term_gate_on(t.gate_field, sc) || return 0.0
    gam_liq, outs_l = eval_gamma(t.gamLiq, sc, c, mw, sc.aLiq, sc.rLiq)
    gam_ice, outs_i = eval_gamma(t.gamIce, sc, c, mw, sc.aIce, sc.rIce)
    return cloud_het(sc, sqrt(mw), gam_liq, gam_ice,
                     _eval_branch(t.brLiq, sc, outs_l),
                     _eval_branch(t.brIce, sc, outs_i))
end

function _term_k(t::HetN2O5Term, sc::HetScenario, c, mw::Float64)
    if t.geometry == "SNA_ORG"
        c_nit, c_cl = get(c, "NIT", 0.0), get(c, "SALACL", 0.0)
    else
        c_nit, c_cl = get(c, "NITs", 0.0), get(c, "SALCCL", 0.0)
    end
    gamma, y_clno2, rp, sa = n2o5_inorgorg(sc, t.geometry, c_nit, c_cl, mw)
    k_tmp = ars_l1k(sc, (t.clear ? sc.ClearFr : 1.0) * sa, rp, gamma, sqrt(mw))
    return t.mode == "hno3" ? k_tmp * (1.0 - t.y_scale * y_clno2) :
                              k_tmp * t.y_scale * y_clno2
end

# ═════════════════════════════════════════════════════════════════════════════
# The kinetics law
# ═════════════════════════════════════════════════════════════════════════════

"""
    GeosHetUptake(function_name, mw_species, mw, gates, terms, second_order,
                  state_second_order, tail)

The `gc-het-uptake` AND `gc-het-halide-uptake` kinetics law (P2 reuses the
struct — the driver's het_type is unchanged): parsed het-params + the schema
evaluator.  Lowers through its own `ChemMechSim.symbolic_rate` extension
(direction A step 2 — the six gc-* gas-law seam in GeosRates.jl): the
rate-law expression lives IN the RHS over named default-0 scenario
parameters that the law's refresh layer (`geos_het_layer`) writes on a dt
grid from a `HetScenario` + concentrations.  `second_order` is the PRESCRIBED
educt's scenario-dict key (`nothing` on order-1 rows; option B — the educt
left the equation at freeze time, its concentration comes from
HetScenario.educt_conc).  `state_second_order` (P2, halide gas-educt rows)
names an educt that STAYS a state reactant (H2O/HCl/HBr/SO2 — a real tracer,
not a reservoir): row order 2, RHS = k_{j}_K2·[gas]·[educt] with the
kIIR1Ltd fold refreshed per tick from the STATE educt concentration.  `tail`
(:none or :HSO3m/:SO3mm) multiplies the folded k by the scenario fraction
AFTER kIIR1Ltd (the HOCl SO2 rows).
"""
struct GeosHetUptake <: AbstractKinetics
    function_name::String
    mw_species::String
    mw::Float64
    gates::Vector{String}
    terms::Vector{HetTerm}
    second_order::Union{String,Nothing}
    state_second_order::Union{String,Nothing}
    tail::Symbol
end

GeosHetUptake(function_name, mw_species, mw, gates, terms, second_order) =
    GeosHetUptake(function_name, mw_species, mw, gates, terms, second_order,
                  nothing, :none)

# The resistor reads √T → the box's T parameter must exist (ctx.T).
ChemMechSim.needs_T(::GeosHetUptake) = true

# —— minted-parameter naming (shared walk: symbolic_rate + _row_plan) ———————
# All minted parameters default 0 and carry the dimensionless unit u"1"
# (CGS magnitudes; units are documentation here — the box lowers with
# checks=false like every large mechanism).  SHARED scenario inputs use fixed
# names (het_xArea_3, het_ClearFr, …): minting the same name twice yields the
# same parameter (Symbolics name identity — pinned by a test), so rows share
# one knob per scenario input.  Per-row params carry the reaction index j
# (= ctx.j = enumerate(mech.reactions), the same j the layer sees).

_rp(name::Symbol) = ChemMechSim.rate_param(name, 0.0, u"1")

_area_name(i::Int) = i == ACL_IDX ? :het_aClArea : Symbol("het_xArea_", i)
_radi_name(i::Int) = i == ACL_IDX ? :het_aClRadi : Symbol("het_xRadi_", i)
_surf_tag(i::Int)  = i == ACL_IDX ? :ACL : i

"""Symbolic twin of `ars_l1k` — the Jacob 2000 resistor over Nums.  The
Float64 guards (γ/radius < 1e-30 → 0) live on the refresh side; here the
default-0 parameters give the same float semantics (γ=0 → c/0 = Inf →
area/Inf = 0)."""
function _ars_sym(area, radius, gamma, srMw::Float64, T, numden)
    dfkg = (9.45e17 / numden) * sqrt(T) * sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    return area / (radius / dfkg + 2.749064e-4 * srMw / (gamma * sqrt(T)))
end

# γ forms that enter the RHS inline (pure arithmetic over T); every other
# kind resolves numerically per refresh tick into its own parameter.
_gamma_sym(g::GammaSpec, T) =
    g.kind === :const ? g.p[1] :
    g.kind === :Texp  ? g.p[1] * exp(g.p[2] / T) :
    g.kind === :T2    ? g.p[1] * exp(g.p[2] + g.p[3] / T + g.p[4] / T^2) :
    nothing            # branchy/reactive → parameter (see _term_plan!)

"""
    _term_expr(t, j, ti, T, mw) -> Num | Float64

Symbolic form of one term — the additive contribution to k inside the RHS.
Paired line-by-line with `_term_plan!` (same j/ti naming); the decomposition
invariant (tests) pins that substituting the plan's refreshed values
reproduces `_term_k(t, sc, c, mw)`.
"""
function _term_expr(t::HetSurfaceTerm, j::Int, ti::Int, T, mw::Float64)
    gate = t.gate_field !== :none ? _rp(Symbol("k_", j, "_gf", ti)) : 1.0
    # gated kheti lookups exist (kheti 4/5/10/11 gate strat) — the gate
    # multiplies the lookup sum exactly as it multiplies the resistor
    t.kheti > 0 && return gate * sum(_rp(_area_name(i)) *
                                     _rp(Symbol("het_kheti_", t.kheti))
                                     for i in t.surfaces)
    scale = t.clear ? _rp(:het_ClearFr) : 1.0
    t.scale_field !== :none &&
        (scale = scale * _rp(Symbol("het_", t.scale_field)))
    srMw = sqrt(mw)
    s = 0.0
    for i in t.surfaces
        γ = _gamma_sym(t.gamma, T)
        γ === nothing && (γ = _rp(Symbol("k_", j, "_g", ti, "_", _surf_tag(i))))
        s += _ars_sym(_rp(_area_name(i)) * scale, _rp(_radi_name(i)), γ,
                      srMw, T, _rp(:het_NUMDEN))
    end
    # branch: a constant folds inline; every other grammar form is
    # scenario-only and resolves per tick (br2-yield / template outputs)
    br = t.branch isa BrConst ? t.branch.v : _rp(Symbol("k_", j, "_br", ti))
    return gate * s * br
end

# cloud term: the whole CloudHet (entrainment branches + γs) resolves per
# refresh tick into one scalar parameter — every branch condition is
# scenario-only, so nothing here depends on the trial state.
_term_expr(t::HetCloudTerm, j::Int, ti::Int, T, mw::Float64) =
    _rp(Symbol("k_", j, "_cl", ti))

function _term_expr(t::HetN2O5Term, j::Int, ti::Int, T, mw::Float64)
    srMw = sqrt(mw)
    sa = _rp(Symbol("k_", j, "_sa", ti))
    num = t.clear ? _rp(:het_ClearFr) * sa : sa
    k = _ars_sym(num, _rp(Symbol("k_", j, "_rp", ti)),
                 _rp(Symbol("k_", j, "_g", ti)), srMw, T, _rp(:het_NUMDEN))
    y = _rp(Symbol("k_", j, "_y", ti))
    return t.mode == "hno3" ? k * (1.0 - t.y_scale * y) : k * (t.y_scale * y)
end

"""
    ChemMechSim.symbolic_rate(kin::GeosHetUptake, rx, ctx) -> rate expression

Direction A step 2: the rate law INSIDE the RHS.  Three row classes:

* order-1 rows: `k_{j}_on · Σ_terms · mass_action` — each surface term
  is the ars_l1k resistor over named scenario parameters and the box T
  parameter; smooth γ forms (const/T/T2) inline; branchy or state-reactive γ
  (Tlin, Tlin-nomax, day-night, rh, rh-step, ice-nat, ref, lin, the Schwartz
  templates) and whole cloud terms resolve per refresh tick into their own
  default-0 parameters; kheti terms stay pure parameter arithmetic; a
  non-constant branch tree resolves into k_{j}_br{ti}.
* `second-order` rows: `k_{j}_K1 · mass_action` — option B: the educt
  is a prescribed scenario concentration, so the kIIR1Ltd fold (guards
  included) resolves per tick into the effective first-order rate k_K1.
  Its guards read the STATE gas concentration, which varies within a step,
  so they cannot enter the RHS.
* `state-second-order` rows (P2, halide gas educts — order 2, educt a state
  reactant): `k_{j}_K2 · [k_{j}_tail] · mass_action(gas, educt)` — the
  kIIR1Ltd fold resolves per tick from the STATE educt concentration; the
  tail (HOCl SO2 rows) multiplies the fold's result, after kIIR1Ltd exactly
  as in the Fortran.

Every minted parameter defaults 0 → a layerless box is structurally
zero-perturbation.  Only the order-1 (uptake) path reads ctx.T — the inline
resistor keeps √T and dfkg(NUMDEN) in the RHS, so a box without a T
parameter cannot host those rows.  The two second-order paths resolve the
whole resistor per tick into k_K1/k_K2 (their RHS references no T at all —
a pure-halide fixture lowers T-less, pinned by the halide fixture testset);
the scenario's T must still equal the box temperature for the refresh.
"""
function ChemMechSim.symbolic_rate(kin::GeosHetUptake, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    want = kin.second_order !== nothing ? 1 :
           kin.state_second_order !== nothing ? 2 : 1
    ctx.order == want || error(
        "symbolic_rate(GeosHetUptake): order-", want, " rows only after the ",
        "option-B freeze (", kin.second_order !== nothing ?
            "prescribed educts are scenario concentrations" :
        kin.state_second_order !== nothing ?
            "state educts stay in the equation" :
            "the uptaking gas is the only reactant", "); got order ",
        ctx.order, " on ", kin.function_name)
    j = ctx.j
    if kin.second_order !== nothing
        return _rp(Symbol("k_", j, "_K1")) *
               ChemMechSim._mass_action(rx.reactants, ctx.cvar)
    end
    if kin.state_second_order !== nothing
        # order-2 rows keep the gas educt in the equation: k_K2 is the bare
        # CGS kII, so the ODE fold ODE_X^(2-1) rides here (the tail is a
        # dimensionless 0..1 factor — fold position immaterial)
        k = _rp(Symbol("k_", j, "_K2")) * ODE_X
        kin.tail === :none || (k = k * _rp(Symbol("k_", j, "_tail")))
        return k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
    end
    # order-1 uptake path: the inline resistor reads ctx.T (see docstring)
    ctx.T === nothing && error(
        "symbolic_rate(GeosHetUptake): the resistor needs the T parameter, ",
        "but the box has none (", kin.function_name, ")")
    expr = 0.0
    for (ti, t) in enumerate(kin.terms)
        expr += _term_expr(t, j, ti, ctx.T, kin.mw)
    end
    if !isempty(kin.gates)
        expr = _rp(Symbol("k_", j, "_on")) * expr
    end
    return expr * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

# ═════════════════════════════════════════════════════════════════════════════
# The refresh walk (one plan for both minting and value refresh)
# ═════════════════════════════════════════════════════════════════════════════

"""
    _row_plan(kin, j) -> Vector{Pair{Symbol,Function}}

Every minted parameter of row `j` with its refresh value function
`(sc, c) -> Float64` — the SAME walk symbolic_rate mints from, so the two
sides cannot drift (the layer errors loudly on any name the system lacks;
the decomposition test pins value agreement).  Shared scenario inputs
(het_xArea_S, het_NUMDEN, het_ClearFr, het_<field>, het_kheti_i) appear in
many rows' plans — same name, same value function, deduped by the layer.
"""
function _row_plan(kin::GeosHetUptake, j::Int)
    out = Pair{Symbol,Any}[]
    if kin.second_order !== nothing
        # gates folded in via geos_het_k (no separate k_{j}_on for these rows)
        push!(out, Symbol("k_", j, "_K1") => ((sc, c) -> geos_het_k(kin, sc, c)))
        return out
    end
    if kin.state_second_order !== nothing
        # same fold shape, but the educt is a STATE species: k_K2 returns the
        # BARE second-order row constant kII (gates + terms + kIIR1Ltd, tail
        # NOT folded) — the tail rides its own k_{j}_tail parameter and the
        # RHS multiplies it back, so feeding geos_het_k here would count the
        # tail twice (caught by the fixture decomposition invariant)
        push!(out, Symbol("k_", j, "_K2") => ((sc, c) -> _state_kii(kin, sc, c)))
        kin.tail === :none ||
            push!(out, Symbol("k_", j, "_tail") =>
                  ((sc, c) -> getproperty(sc, kin.tail)))
        return out
    end
    for (ti, t) in enumerate(kin.terms)
        _term_plan!(out, t, j, ti, kin.mw)
    end
    if !isempty(kin.gates)
        push!(out, Symbol("k_", j, "_on") =>
              ((sc, c) -> _gates_on(kin, sc) ? 1.0 : 0.0))
    end
    return out
end

function _term_plan!(out, t::HetSurfaceTerm, j::Int, ti::Int, mw::Float64)
    t.gate_field !== :none &&
        push!(out, Symbol("k_", j, "_gf", ti) =>
              ((sc, c) -> _term_gate_on(t.gate_field, sc) ? 1.0 : 0.0))
    if t.kheti > 0
        for i in t.surfaces
            push!(out, _area_name(i) =>
                  ((sc, c) -> _surface(sc, i)[1]))
        end
        push!(out, Symbol("het_kheti_", t.kheti) =>
              ((sc, c) -> sc.KHETI_SLA[t.kheti]))
        return
    end
    t.clear && push!(out, :het_ClearFr => ((sc, c) -> sc.ClearFr))
    t.scale_field !== :none &&
        push!(out, Symbol("het_", t.scale_field) =>
              ((sc, c) -> getproperty(sc, t.scale_field)))
    push!(out, :het_NUMDEN => ((sc, c) -> sc.NUMDEN))
    if _gamma_sym(t.gamma, 1.0) === nothing       # branchy/reactive γ → param
        for i in t.surfaces
            push!(out, Symbol("k_", j, "_g", ti, "_", _surf_tag(i)) =>
                  ((sc, c) -> eval_gamma(t.gamma, sc, c, mw, _surface(sc, i)...)[1]))
        end
    end
    # non-constant branch → its own tick parameter (template outputs are
    # radius-independent k-ratios, so any surface's evaluation feeds BrOut)
    t.branch isa BrConst ||
        push!(out, Symbol("k_", j, "_br", ti) =>
              ((sc, c) -> begin
                   area, radius = _surface(sc, t.surfaces[1])
                   _, outs = eval_gamma(t.gamma, sc, c, mw, area, radius)
                   _eval_branch(t.branch, sc, outs)
               end))
    for i in t.surfaces
        push!(out, _area_name(i) => ((sc, c) -> _surface(sc, i)[1]))
        push!(out, _radi_name(i) => ((sc, c) -> _surface(sc, i)[2]))
    end
    return
end

function _term_plan!(out, t::HetCloudTerm, j::Int, ti::Int, mw::Float64)
    push!(out, Symbol("k_", j, "_cl", ti) => ((sc, c) -> _term_k(t, sc, c, mw)))
    return
end

function _term_plan!(out, t::HetN2O5Term, j::Int, ti::Int, mw::Float64)
    parts(sc, c) = t.geometry == "SNA_ORG" ?
        n2o5_inorgorg(sc, t.geometry, get(c, "NIT", 0.0), get(c, "SALACL", 0.0), mw) :
        n2o5_inorgorg(sc, t.geometry, get(c, "NITs", 0.0), get(c, "SALCCL", 0.0), mw)
    push!(out, Symbol("k_", j, "_g", ti)  => ((sc, c) -> parts(sc, c)[1]))
    push!(out, Symbol("k_", j, "_y", ti)  => ((sc, c) -> parts(sc, c)[2]))
    push!(out, Symbol("k_", j, "_rp", ti) => ((sc, c) -> parts(sc, c)[3]))
    push!(out, Symbol("k_", j, "_sa", ti) => ((sc, c) -> parts(sc, c)[4]))
    t.clear && push!(out, :het_ClearFr => ((sc, c) -> sc.ClearFr))
    push!(out, :het_NUMDEN => ((sc, c) -> sc.NUMDEN))
    return
end

"""
    geos_het_k(kin, sc, c) -> k

Evaluate the row's rate constant at scenario `sc` with concentrations `c`
(Dict name → molec/cm³; kernels read O3 and the N2O5-reactor NIT/SALACL/
NITs/SALCCL entries).  Return semantics by row class:

* order-1 and `second-order` rows (educt STRIPPED, option B): the effective
  FIRST-order rate [s⁻¹] — the prescribed educt folds through kIIR1Ltd,
  `kII(c_gas, c_educt, k1)·c_educt`, guards included.
* `state-second-order` rows (P2 halide, educt KEPT — H2O/HCl/HBr/SO2 are
  real tracers): the SECOND-order row constant kII [cm³/molec/s] with the
  tail already multiplied — the FULL row constant, exactly the Fortran fold
  order (the θ fraction folds inside the Fortran function).  The lowered
  RHS keeps the tail on its own parameter and refreshes k_K2 BARE — see
  `_state_kii` / `_row_plan`.
"""
function geos_het_k(kin::GeosHetUptake, sc::HetScenario, c)
    if kin.state_second_order !== nothing
        k = _state_kii(kin, sc, c)
        kin.tail === :none || (k *= getproperty(sc, kin.tail))
        return k
    end
    _gates_on(kin, sc) || return 0.0
    k1 = 0.0
    for t in kin.terms
        k1 += _term_k(t, sc, c, kin.mw)
    end
    if kin.second_order === nothing
        return k1
    end
    cE = get(sc.educt_conc, kin.second_order, 0.0)
    return kiir1_ltd(get(c, kin.mw_species, 0.0), cE, k1) * cE
end

"""
    _state_kii(kin, sc, c) -> kII

The BARE second-order constant of a `state-second-order` row: row gates +
surface terms + the kIIR1Ltd fold, WITHOUT the tail.  `geos_het_k` multiplies
the tail back on top (full-k Fortran-ref semantics); the refresh plan lowers
this bare value into `k_{j}_K2` so the RHS's own `k_{j}_tail` factor counts
the θ fraction exactly once.
"""
function _state_kii(kin::GeosHetUptake, sc::HetScenario, c)
    _gates_on(kin, sc) || return 0.0
    k1 = 0.0
    for t in kin.terms
        k1 += _term_k(t, sc, c, kin.mw)
    end
    return kiir1_ltd(get(c, kin.mw_species, 0.0),
                     get(c, kin.state_second_order, 0.0), k1)
end

# ═════════════════════════════════════════════════════════════════════════════
# GeosKMT — the gc-het-sulfate-seasalt family (6 rows, K_MT(1..6))
# ═════════════════════════════════════════════════════════════════════════════

"""
    GeosKMT(function_name, index, mw_species, mw, surface, gamma, educt, div_o3)

The `gc-het-sulfate-seasalt` kinetics law — SO2/HCl/HNO3 uptake on alkaline
sea salt (fullchem_SulfurAqChem, hand-authored K_MT_TABLE in
parsers/rate_registry/het_k_mt.py).  Same RHS shape as GeosHetUptake
(direction A step 2): the `ars_l1k` resistor lives IN the RHS over named
default-0 scenario parameters; the refresh tick resolves the EFFECTIVE γ
(design §4.1 — not an opaque k_j), with kIIR1Ltd's two lifetime floors
(HET_MIN_LIFE = 1e-3 s) expressed as a γ cap:

    γ_eff = min(γ_row, γ_max),  k_target = HET_MIN_RATE·min(1, [educt]/[gas])
    γ_max = 2.749064e-4·srMw/(√T·(A/k_target − r/Dfkg))    (if A/k_target > r/Dfkg)

(Ars_L1k is monotone in γ, so capping γ at the value that reproduces
k_target is exact; an unreachable target leaves γ_row).  Gates:
educt_conc[educt] > 0.1 (molec/cm³) and, on the div_o3 rows, [O3] > 1e10 —
else γ_eff = 0 and the resistor's γ < 1e-30 guard gives the structural
zero.  `educt` (SALAAL/SALCAL) is environmentalized exactly like the
uptake second-order educts: prescribed via HetScenario.educt_conc, never a
state reactant.  `div_o3` rows (SO2+O3) keep O3 in the equation (order 2)
and fold 1/[O3] per tick (`k_{j}_o3inv`, itself 0 when the O3 gate fails —
avoids 0·Inf = NaN), preserving the Fortran's ÷C(ind_O3) mass action.
"""
struct GeosKMT <: AbstractKinetics
    function_name::String
    index::Int                 # K_MT(1..6) — diagnostics parity
    mw_species::String         # SO2 / HCl / HNO3 (the limiting gas)
    mw::Float64
    surface::Int               # bin index: SSA = 11 (SALAAL), SSC = 12 (SALCAL)
    gamma::Float64             # the row's uptake coefficient (per-ROW constant)
    educt::String              # SALAAL / SALCAL — HetScenario.educt_conc key
    div_o3::Bool               # SO2+O3 rows: RHS folds k_{j}_o3inv = 1/[O3]
end

ChemMechSim.needs_T(::GeosKMT) = true

"""The refresh tick's γ_eff (design §4.1) — see the GeosKMT docstring."""
function _kmt_gamma(kin::GeosKMT, sc::HetScenario, c)
    cE = get(sc.educt_conc, kin.educt, 0.0)
    cE <= 0.1 && return 0.0                     # SulfurAqChem div-by-zero guard
    kin.div_o3 && get(c, "O3", 0.0) <= 1.0e10 && return 0.0
    cgas = get(c, kin.mw_species, 0.0)
    area, radius = _surface(sc, kin.surface)
    srMw = sqrt(kin.mw)
    dfkg = (9.45e17 / sc.NUMDEN) * sqrt(sc.T) * sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    # zero gas → k_target unreachable → no cap (Julia's 1/0.0 = Inf gives
    # A/Inf = Inf, s < 0 below) — matches the Fortran IEEE semantics
    k_target = 1.0e3 * (cgas > 0.0 ? min(1.0, cE / cgas) : Inf)
    s = area / k_target - radius / dfkg
    g = kin.gamma
    s > 0.0 && (g = min(g, 2.749064e-4 * srMw / (sqrt(sc.T) * s)))
    return g
end

function ChemMechSim.symbolic_rate(kin::GeosKMT, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error(
        "symbolic_rate(GeosKMT): the resistor needs the T parameter, but ",
        "the box has none (", kin.function_name, ")")
    want = kin.div_o3 ? 2 : 1
    ctx.order == want || error(
        "symbolic_rate(GeosKMT): K_MT order is ", want, " after the option-B ",
        "freeze (educts are scenario concentrations; div-o3 rows keep O3); ",
        "got ", ctx.order, " on ", kin.function_name, "(", kin.index, ")")
    j = ctx.j
    k = _ars_sym(_rp(_area_name(kin.surface)), _rp(_radi_name(kin.surface)),
                 _rp(Symbol("k_", j, "_g1")), sqrt(kin.mw), ctx.T,
                 _rp(:het_NUMDEN))
    kin.div_o3 && (k = k * _rp(Symbol("k_", j, "_o3inv")))
    # div-o3 rows are order 2 (O3 stays a state reactant): fold the CGS k
    # with ODE_X^(2-1); the plain order-1 rows need no fold
    kin.div_o3 && (k = k * ODE_X)
    return k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function _row_plan(kin::GeosKMT, j::Int)
    out = Pair{Symbol,Any}[]
    push!(out, Symbol("k_", j, "_g1") => ((sc, c) -> _kmt_gamma(kin, sc, c)))
    kin.div_o3 && push!(out, Symbol("k_", j, "_o3inv") => ((sc, c) ->
        begin
            o3 = get(c, "O3", 0.0)
            o3 <= 1.0e10 ? 0.0 : 1.0 / o3
        end))
    push!(out, _area_name(kin.surface) =>
          ((sc, c) -> _surface(sc, kin.surface)[1]))
    push!(out, _radi_name(kin.surface) =>
          ((sc, c) -> _surface(sc, kin.surface)[2]))
    push!(out, :het_NUMDEN => ((sc, c) -> sc.NUMDEN))
    return out
end

"""Direct Fortran-transcription evaluation (the tests' reference path):
gates → k_ex = Ars_L1k(area, radius, γ_row, srMw) → kIIR1Ltd·[educt] →
÷[O3] on the div_o3 rows.  Returns the POST-STRIP row constant, the same
quantity the γ path yields — the Julia test pins their agreement."""
function geos_het_k(kin::GeosKMT, sc::HetScenario, c)
    cE = get(sc.educt_conc, kin.educt, 0.0)
    cE <= 0.1 && return 0.0
    o3 = get(c, "O3", 0.0)
    kin.div_o3 && o3 <= 1.0e10 && return 0.0
    area, radius = _surface(sc, kin.surface)
    k_ex = ars_l1k(sc, area, radius, kin.gamma, sqrt(kin.mw))
    k = kiir1_ltd(get(c, kin.mw_species, 0.0), cE, k_ex) * cE
    kin.div_o3 && (k = k / o3)
    return k
end

# ═════════════════════════════════════════════════════════════════════════════
# Family gc-het-aqueous — K_CLD(1..6): in-cloud S(IV) chemistry (P3)
# ═════════════════════════════════════════════════════════════════════════════

"""
    GeosKCld(function_name, index)

The `gc-het-aqueous` kinetics law — K_CLD(index), in-cloud aqueous S(IV)
chemistry (AQCHEM_SO2, fullchem_SulfurChemFuncs.F90 :3272 + the K_CLD
assembly :1355; P3 of the three-family design).  het-params carry ONLY
`index` (a flat top-level reaction key — no het-params block): every
coefficient is a family literal in the kernel.  Unlike the uptake
families there is no γ and no resistor — an aqueous reactor is not
surface uptake.  The RHS keeps the six product formulas themselves over
~29 SHARED default-0 scenario parameters (one mint per quantity —
Symbolics name identity; design §4.1: the tick resolves the
intermediates, not k_j), and the refresh tick resolves the §1.5
equilibrium chain (dissociation → effective Henry → gas fractions;
closed algebra, no pH iteration — the ~1500-line SET_SO2 Newton solve is
scenario-ized into HetScenario fields) into those parameters.
needs_T = false (the halide state-second-order precedent): all
complexity is invisible to the ODE and every knob is one inspectable
physical quantity.

Scenario inputs: T, P_atm, LWC (in-cloud liquid water [m³ H₂O/m³ air]),
FC = CldFr, Hplus = phCloud [mol/L], MnII/FeIII [mol/L], NUMDEN (CNVFAC
= 1/NUMDEN — the Fortran's 1e3·AIRMW/(AIRDEN·AVO), ideal-gas equivalent).
Entry gate (SET_SO2 :1069; off → the WHOLE family is structurally zero —
every chain parameter refreshes to 0 and the product formulas fold the
zero, exactly the Fortran's K_CLD = 0): FC > 1e-4, SO2 > MINDAT (1e-20
v/v), T > 258 K, LWC > 1e-20, plus H⁺ > 0 to guard the dissociation
divisions.

Row forms (native orders 2/2/1/2/1/3 — no freeze strips; R = 0.08205
atm·L/(mol·K), AQCHEM_SO2's own :3272 parameter, NOT the module's
RGASLATM = 0.08206):

```
 1  SO2 + H2O2 = SO4      KH2O2·Ks1·FHCH2O2·HCSO2·XH2O2g·XSO2g·P·LWC·RT·FC·CNVFAC
 2  SO2 + O3   = SO4      (KO0·XSO2aq+KO1·XHSO3+KO2·XSO3)·FHCSO2·XSO2g·P·HCO3·XO3g·LWC·RT·FC·CNVFAC
 3  SO2        = SO4      FHCSO2·XSO2g·metcat·LWC·RT·FC          [1/s — no P, no CNVFAC]
 4  CH2O + SO2 = HMS      (KHCHO1·XHSO3+KHCHO2·XSO3)·FHCSO2·XSO2g·P·HCHCHO·XCH2Og·LWC·RT·FC·CNVFAC
 5  HMS        = SO2+CH2O 0.7·KHMS·Kw1·H⁺⁻·FC                    [1/s]
 6  HMS+OH+SO2 = 2SO4+…   1e-19·0.7·KHMS2·FC·k_{j}_so2inv        (÷[SO2] compensates the equation's
                          SO2 mass action — SDE 2023-10-21; so2inv is 0 when the SO2 gate fails,
                          avoiding 0·Inf = NaN)
```

Two design-doc abbreviations the Fortran does NOT make (found by
transcription, 2026-10-31): KaqH2O2 carries plain HCSO2 (not FHCSO2),
and KaqHCHO carries the HCHO Henry factors P·HCHCHO·XCH2Og.
"""
struct GeosKCld <: AbstractKinetics
    function_name::String
    index::Int                  # K_CLD(1..6) — selects the row formula
end

ChemMechSim.needs_T(::GeosKCld) = false

const R_AQ      = 0.08205       # atm·L/(mol·K) — AQCHEM_SO2 :3272 (≠ RGASLATM)
const MINDAT_VV = 1.0e-20       # SET_SO2 SO2 floor [v/v] (:932)

"""
The §1.5 equilibrium chain resolved at one tick (shared by every row's
plan closure and geos_het_k): gate → the full AQCHEM_SO2 intermediate
set.  Returns `nothing` when the entry gate fails — every parameter
refreshes to 0.  Chain field names ARE the parameter names minus the
`het_` prefix (the `_row_plan` mapping relies on it).
"""
function _kcl_chain(sc::HetScenario, c)
    cnv = 1.0 / sc.NUMDEN                      # CNVFAC⁻¹ (specific volume)
    so2 = get(c, "SO2", 0.0)
    h = sc.phCloud
    (sc.CldFr > 1.0e-4 && sc.T > 258.0 && sc.LWC > 1.0e-20 && h > 0.0 &&
     so2 * cnv > MINDAT_VV) || return nothing
    T, P, LWC, FC = sc.T, sc.P_atm, sc.LWC, sc.CldFr
    RT = R_AQ * T
    tref = 298.15 / T - 1.0
    Ks1  = 1.30e-2 * exp(6.75 * tref)
    Ks2  = 6.31e-8 * exp(5.05 * tref)
    XSO2aq = 1.0 / (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    XHSO3  = 1.0 / (1.0 + h / Ks1 + Ks2 / h)
    XSO3   = 1.0 / (1.0 + h / Ks2 + h * h / (Ks1 * Ks2))
    HCSO2  = 1.22 * exp(10.55 * tref)
    FHCSO2 = HCSO2 * (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    XSO2g  = 1.0 / (1.0 + FHCSO2 * RT * LWC)
    KH2O2   = 6.31e14 * exp(-4760.0 / T)
    Kh1     = 2.20e-12 * exp(-12.52 * tref)
    HCH2O2  = 7.45e4 * exp(22.21 * tref)
    FHCH2O2 = HCH2O2 * (1.0 + Kh1 / h)
    XH2O2g  = 1.0 / (1.0 + FHCH2O2 * RT * LWC)
    KO0  = 2.40e4
    KO1  = 3.49e12 * exp(-4830.0 / T)
    KO2  = 7.32e14 * exp(-4030.0 / T)
    HCO3 = 1.13e-2 * exp(8.51 * tref)
    XO3g = 1.0 / (1.0 + HCO3 * RT * LWC)
    KHCHO1 = 7.9e2 * exp(-16.44 * tref)
    KHCHO2 = 2.5e7 * exp(-6.04 * tref)
    KHMS   = 3.6e3 * exp(-15.09 * tref)
    KHMS2  = 2.65e8 * exp(-5.03 * tref)
    Khc1    = 2.53e3 * exp(13.48 * tref)
    Kw1     = 1.0e-14 * exp(-22.51 * tref)
    HCHCHO  = 2.5 * exp(21.6 * tref)
    XCH2Og  = 1.0 / (1.0 + HCHCHO * (1.0 + Khc1) * RT * LWC)
    metcat  = 750.0 * sc.MnII + 2600.0 * sc.FeIII + 1.0e10 * sc.MnII * sc.FeIII
    return (KH2O2=KH2O2, Ks1=Ks1, FHCH2O2=FHCH2O2, HCSO2=HCSO2,
            XH2O2g=XH2O2g, XSO2g=XSO2g, P=P, LWC=LWC, RT=RT, FC=FC,
            CNVFAC=cnv, KO0=KO0, KO1=KO1, KO2=KO2, XSO2aq=XSO2aq,
            XHSO3=XHSO3, XSO3=XSO3, FHCSO2=FHCSO2, HCO3=HCO3, XO3g=XO3g,
            metcat=metcat, KHCHO1=KHCHO1, KHCHO2=KHCHO2, HCHCHO=HCHCHO,
            XCH2Og=XCH2Og, KHMS=KHMS, KHMS2=KHMS2, Kw1=Kw1, Hinv=1.0 / h)
end

# one plan closure's value: 0 when the gate is off (the structural zero
# every row's product formula folds)
_kcl_param(sc::HetScenario, c, f::Symbol) =
    (ch = _kcl_chain(sc, c); ch === nothing ? 0.0 : getproperty(ch, f))

# which shared parameters each row's RHS reads — the plan mints exactly
# these (a name the walk misses errors loudly at refresh; the layer
# dedups the shared ones across rows)
const _KCL_ROW_PARAMS = (
    (:het_KH2O2, :het_Ks1, :het_FHCH2O2, :het_HCSO2, :het_XH2O2g, :het_XSO2g,
     :het_P, :het_LWC, :het_RT, :het_FC, :het_CNVFAC),                     # 1
    (:het_KO0, :het_KO1, :het_KO2, :het_XSO2aq, :het_XHSO3, :het_XSO3,
     :het_FHCSO2, :het_XSO2g, :het_P, :het_HCO3, :het_XO3g, :het_LWC,
     :het_RT, :het_FC, :het_CNVFAC),                                       # 2
    (:het_FHCSO2, :het_XSO2g, :het_metcat, :het_LWC, :het_RT, :het_FC),    # 3
    (:het_KHCHO1, :het_KHCHO2, :het_XHSO3, :het_XSO3, :het_FHCSO2, :het_XSO2g,
     :het_P, :het_HCHCHO, :het_XCH2Og, :het_LWC, :het_RT, :het_FC,
     :het_CNVFAC),                                                         # 4
    (:het_KHMS, :het_Kw1, :het_Hinv, :het_FC),                             # 5
    (:het_KHMS2, :het_FC),                                                 # 6 (+ so2inv)
)

function ChemMechSim.symbolic_rate(kin::GeosKCld, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    want = (2, 2, 1, 2, 1, 3)[kin.index]
    ctx.order == want || error(
        "symbolic_rate(GeosKCld): K_CLD(", kin.index, ") equation order is ",
        want, " (native — no freeze strips in this family); got ", ctx.order)
    j = ctx.j
    p = _rp
    # ODE unit fold (ODE_X): order-2 rows (1/2/4) ×X, row 6 (order 3) ×X²;
    # the order-1 metal/HMS rows (3, 5) are exempt — k_CGS ≡ k_SI
    fold = want == 2 ? ODE_X : want == 3 ? ODE_X^2 : 1.0
    if kin.index == 1
        k = p(:het_KH2O2) * p(:het_Ks1) * p(:het_FHCH2O2) * p(:het_HCSO2) *
            p(:het_XH2O2g) * p(:het_XSO2g) * p(:het_P) * p(:het_LWC) *
            p(:het_RT) * p(:het_FC) * p(:het_CNVFAC)
    elseif kin.index == 2
        k = (p(:het_KO0) * p(:het_XSO2aq) + p(:het_KO1) * p(:het_XHSO3) +
             p(:het_KO2) * p(:het_XSO3)) * p(:het_FHCSO2) * p(:het_XSO2g) *
            p(:het_P) * p(:het_HCO3) * p(:het_XO3g) * p(:het_LWC) *
            p(:het_RT) * p(:het_FC) * p(:het_CNVFAC)
    elseif kin.index == 3
        k = p(:het_FHCSO2) * p(:het_XSO2g) * p(:het_metcat) * p(:het_LWC) *
            p(:het_RT) * p(:het_FC)
    elseif kin.index == 4
        k = (p(:het_KHCHO1) * p(:het_XHSO3) + p(:het_KHCHO2) * p(:het_XSO3)) *
            p(:het_FHCSO2) * p(:het_XSO2g) * p(:het_P) * p(:het_HCHCHO) *
            p(:het_XCH2Og) * p(:het_LWC) * p(:het_RT) * p(:het_FC) *
            p(:het_CNVFAC)
    elseif kin.index == 5
        k = 0.7 * p(:het_KHMS) * p(:het_Kw1) * p(:het_Hinv) * p(:het_FC)
    else
        k = 1.0e-19 * 0.7 * p(:het_KHMS2) * p(:het_FC) *
            p(Symbol("k_", j, "_so2inv"))
    end
    return k * fold * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function _row_plan(kin::GeosKCld, j::Int)
    out = Pair{Symbol,Any}[]
    for s in _KCL_ROW_PARAMS[kin.index]
        f = Symbol(String(s)[5:end])                # het_X ↔ chain field X
        push!(out, s => ((sc, c) -> _kcl_param(sc, c, f)))
    end
    # row 6: the ÷[SO2] compensation (0 on gate-off avoids 0·Inf = NaN;
    # gate-on guarantees SO2 > MINDAT, so the division is safe)
    kin.index == 6 && push!(out, Symbol("k_", j, "_so2inv") => ((sc, c) ->
        _kcl_chain(sc, c) === nothing ? 0.0 : 1.0 / get(c, "SO2", 0.0)))
    return out
end

"""Direct Fortran-transcription evaluation (the tests' reference path):
gate → AQCHEM_SO2 intermediates → the K_CLD(index) assembly (:1355).
Row 6 divides by [SO2] molec/cm³ exactly as the Fortran does."""
function geos_het_k(kin::GeosKCld, sc::HetScenario, c)
    ch = _kcl_chain(sc, c)
    ch === nothing && return 0.0
    i = kin.index
    if i == 1
        return ch.KH2O2 * ch.Ks1 * ch.FHCH2O2 * ch.HCSO2 * ch.XH2O2g *
               ch.XSO2g * ch.P * ch.LWC * ch.RT * ch.FC * ch.CNVFAC
    elseif i == 2
        return (ch.KO0 * ch.XSO2aq + ch.KO1 * ch.XHSO3 + ch.KO2 * ch.XSO3) *
               ch.FHCSO2 * ch.XSO2g * ch.P * ch.HCO3 * ch.XO3g *
               ch.LWC * ch.RT * ch.FC * ch.CNVFAC
    elseif i == 3
        return ch.FHCSO2 * ch.XSO2g * ch.metcat * ch.LWC * ch.RT * ch.FC
    elseif i == 4
        return (ch.KHCHO1 * ch.XHSO3 + ch.KHCHO2 * ch.XSO3) * ch.FHCSO2 *
               ch.XSO2g * ch.P * ch.HCHCHO * ch.XCH2Og * ch.LWC * ch.RT *
               ch.FC * ch.CNVFAC
    elseif i == 5
        return 0.7 * ch.KHMS * ch.Kw1 * ch.Hinv * ch.FC
    else
        return 1.0e-19 * 0.7 * ch.KHMS2 * ch.FC / get(c, "SO2", 0.0)
    end
end

"""Single-source gate predicate (geos_het_k short-circuit + the symbolic
side's k_{j}_on refresh value)."""
function _gate_on(gate::String, sc::HetScenario)
    gate == "troposphere"  && return !sc.stratBox
    gate == "stratosphere" && return sc.stratBox
    gate == "rh>=35"       && return sc.RELHUM >= CRITRH
    error("geos_het_rates: unknown gate \"", gate, "\"")
end

_gates_on(kin::GeosHetUptake, sc::HetScenario) =
    all(_gate_on(g, sc) for g in kin.gates)

# ═════════════════════════════════════════════════════════════════════════════
# YAML parsing (loud: schema drift must not load silently)
# ═════════════════════════════════════════════════════════════════════════════



function _parse_gamma(d, eq::String)
    # allowed keys = the 12 forms + the kernel sub-keys (scale/water/conc/
    # radius/do-scale pair with "from"; ph/hp/cl/br are the Schwartz
    # templates' scenario inputs; "@raw" is resolved extractor-side and
    # never reaches YAML)
    out_keys = ("const", "T", "T2", "Tlin", "Tlin-nomax", "day-night", "rh",
                "rh-step", "ice-nat", "ref", "lin", "from", "scale", "water",
                "conc", "radius", "do-scale", "ph", "hp", "cl", "br")
    extra = sort!(setdiff!(String.(collect(keys(d))), collect(out_keys)))
    isempty(extra) || error("geos_het_rates: \"", eq, "\": gamma carries unknown ",
                            "key(s): ", join(extra, ", "))
    if haskey(d, "const")
        return GammaSpec(:const, (Float64(d["const"]), 0.0, 0.0, 0.0))
    elseif haskey(d, "T")
        v = Float64.(d["T"]); length(v) == 2 || _gerr(eq, "T", 2)
        return GammaSpec(:Texp, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "T2")
        v = Float64.(d["T2"]); length(v) == 4 || _gerr(eq, "T2", 4)
        return GammaSpec(:T2, (v[1], v[2], v[3], v[4]))
    elseif haskey(d, "Tlin")
        v = Float64.(d["Tlin"]); length(v) == 2 || _gerr(eq, "Tlin", 2)
        return GammaSpec(:Tlin, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "Tlin-nomax")
        # NO max(·,0) clamp — BrNO3's Deiber form goes negative at
        # stratospheric T; the ars_l1k γ < 1e-30 guard zeroes it
        v = Float64.(d["Tlin-nomax"]); length(v) == 2 || _gerr(eq, "Tlin-nomax", 2)
        return GammaSpec(:tlinnomax, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "day-night")
        v = Float64.(d["day-night"]); length(v) == 2 || _gerr(eq, "day-night", 2)
        return GammaSpec(:daynight, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "rh")
        v = d["rh"]
        (length(v) == 2 && length.(v) == [2, 2]) ||
            error("geos_het_rates: \"", eq, "\": gamma rh form must be ",
                  "[[r0,v0],[r1,v1]]")
        return GammaSpec(:rh, (Float64(v[1][1]), Float64(v[1][2]),
                               Float64(v[2][1]), Float64(v[2][2])))
    elseif haskey(d, "rh-step")
        v = Float64.(d["rh-step"]); length(v) == 3 || _gerr(eq, "rh-step", 3)
        return GammaSpec(:rhstep, (v[1], v[2], v[3], 0.0))
    elseif haskey(d, "ice-nat")
        v = Float64.(d["ice-nat"]); length(v) == 2 || _gerr(eq, "ice-nat", 2)
        return GammaSpec(:icenat, (v[1], v[2], 0.0, 0.0))
    elseif haskey(d, "ref")
        return GammaSpec(:ref, ntuple(_ -> 0.0, 4), Symbol(d["ref"]),
                         :none, :none, false, 1.0)
    elseif haskey(d, "lin")
        v = d["lin"]; length(v) == 2 ||
            error("geos_het_rates: \"", eq, "\": gamma lin form must be [a, field]")
        return GammaSpec(:lin, (Float64(v[1]), 0.0, 0.0, 0.0), Symbol(v[2]),
                         :none, :none, false, 1.0)
    elseif haskey(d, "from")
        f = String(d["from"])
        if f == "gam-no3"
            water = _field_symbol(d["water"], Float64, eq, "gam-no3 water")
            conc = _field_symbol(d["conc"], Float64, eq, "gam-no3 conc")
            scale = haskey(d, "scale") ? Float64(d["scale"]) : 1.0
            return GammaSpec(:gam_no3, ntuple(_ -> 0.0, 4), conc, :none,
                             water, false, scale)
        elseif f == "gam-o3-br"
            conc = _field_symbol(d["conc"], Float64, eq, "gam-o3-br conc")
            radius = haskey(d, "radius") ?
                     _field_symbol(d["radius"], Float64, eq, "gam-o3-br radius") : :none
            return GammaSpec(:gam_o3_br, ntuple(_ -> 0.0, 4), conc, radius,
                             :none, false, 1.0)
        elseif f == "epox"
            do_scale = haskey(d, "do-scale") ? Bool(d["do-scale"]) : false
            return GammaSpec(:epox, ntuple(_ -> 0.0, 4), :none, :none, :none,
                             do_scale, 1.0)
        elseif f == "gam-clno2"
            ph = _field_symbol(d["ph"], Float64, eq, "gam-clno2 ph")
            cl = _field_symbol(d["cl"], Float64, eq, "gam-clno2 cl")
            br = _field_symbol(d["br"], Float64, eq, "gam-clno2 br")
            return GammaSpec(:gam_clno2, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (ph, cl, br))
        elseif f == "gam-clno3a"
            br = _field_symbol(d["br"], Float64, eq, "gam-clno3a br")
            return GammaSpec(:gam_clno3a, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (br, :none, :none))
        elseif f == "gam-clno3i"
            return GammaSpec(:gam_clno3i, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hobr-a"
            hp = _field_symbol(d["hp"], Float64, eq, "gam-hobr-a hp")
            cl = _field_symbol(d["cl"], Float64, eq, "gam-hobr-a cl")
            br = _field_symbol(d["br"], Float64, eq, "gam-hobr-a br")
            return GammaSpec(:gam_hobr_a, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (hp, cl, br))
        elseif f == "gam-hobr-c"
            return GammaSpec(:gam_hobr_c, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hobr-i"
            return GammaSpec(:gam_hobr_i, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hocl-c"
            return GammaSpec(:gam_hocl_c, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0)
        elseif f == "gam-hocl-a"
            hp = _field_symbol(d["hp"], Float64, eq, "gam-hocl-a hp")
            cl = _field_symbol(d["cl"], Float64, eq, "gam-hocl-a cl")
            return GammaSpec(:gam_hocl_a, ntuple(_ -> 0.0, 4), :none, :none,
                             :none, false, 1.0, (hp, cl, :none))
        else
            error("geos_het_rates: \"", eq, "\": unknown gamma kernel \"", f, "\"")
        end
    end
    error("geos_het_rates: \"", eq, "\": gamma form not recognized: ", d)
end

_gerr(eq, key, n) = error("geos_het_rates: \"", eq, "\": gamma ", key,
                          " form must have ", n, " values")

# scenario fields the schema may reference by name (loud on drift); the P2
# additions (2026-10-31) are the halide templates' chemistry state — pH,
# halide/bisulfite concentrations, cloud fractions, θ coverages, tails
const _FLOAT_FIELDS = Set{Symbol}(Symbol.((
    "gamma_HO2", "Cl_conc_SSA", "Cl_conc_SSC", "Br_conc_SSA", "Br_conc_SSC",
    "Br_conc_Cld", "frac_Br_CldA", "frac_Br_CldC", "frac_Br_CldG",
    "f_Acid_SSA", "f_Acid_SSC", "f_Alk_SSA", "f_Alk_SSC",
    "AWATER_FINE", "AWATER_COARSE", "rLiq", "rIce",
    "Cl_conc_Cld", "phCloud", "phSSA1", "phSSA2", "H_conc_lCl",
    "H_conc_SSA", "H_conc_SSC", "HSO3_aq", "SO3_aq", "TSO3_aq",
    "HSO3m", "SO3mm", "Br_over_Cl_Cld", "Br_over_Cl_SSA", "Br_over_Cl_SSC",
    "frac_Cl_CldA", "frac_Cl_CldC", "frac_Cl_CldG", "frac_SALACL",
    "frac_HSO3_aq", "frac_SO3_aq", "HCl_theta", "HBr_theta", "HNO3_theta")))
const _BOOL_FIELDS = Set{Symbol}(Symbol.((
    "SSA_is_Acid", "SSC_is_Acid", "SSA_is_Alk", "SSC_is_Alk")))

function _field_symbol(name::AbstractString, ::Type{T}, eq::String, where_) where T
    sym = Symbol(name)
    valid = T === Bool ? sym in _BOOL_FIELDS : sym in _FLOAT_FIELDS
    valid || error("geos_het_rates: \"", eq, "\": ", where_, " references ",
                   "unknown scenario field \"", name, "\"")
    return sym
end

# the γ templates' branch-output names (BrOut validates loudly against this
# set — a typo must fail at PARSE time, not at the first refresh tick)
const _BR_OUT_NAMES = (:brCl, :brBr, :brHCl, :brHBr, :brH2O, :brHalide,
                       :brHSO3, :brSO3)

"""Parse one `branch` grammar node: `<number>` | `<Float64-field>` |
`{"out": name}` | `{"1-minus": spec}` | `{"mul": [specs]}` |
`{"br2-yield": {ratio, hi, form}}`."""
function _parse_branch(x, eq::String)
    if x isa Real
        return BrConst(Float64(x))
    elseif x isa AbstractString
        return BrField(_field_symbol(x, Float64, eq, "branch"))
    end
    x isa Dict || error("geos_het_rates: \"", eq, "\": branch form not ",
                        "recognized: ", x)
    ks = String.(collect(keys(x)))
    length(ks) == 1 || error("geos_het_rates: \"", eq, "\": branch dict must ",
                             "carry exactly one key, got ", join(ks, ", "))
    k = ks[1]
    if k == "out"
        out = Symbol(x["out"])
        out in _BR_OUT_NAMES || error(
            "geos_het_rates: \"", eq, "\": branch out \"", x["out"],
            "\" not a template output (", join(string.(_BR_OUT_NAMES), "/"), ")")
        return BrOut(out)
    elseif k == "1-minus"
        return Br1Minus(_parse_branch(x["1-minus"], eq))
    elseif k == "mul"
        return BrMul(HetBranch[_parse_branch(p, eq) for p in x["mul"]])
    elseif k == "br2-yield"
        by = x["br2-yield"]
        form = String(get(by, "form", "yield"))
        form in ("yield", "1-minus-yield") || error(
            "geos_het_rates: \"", eq, "\": br2-yield form must be ",
            "yield|1-minus-yield, got \"", form, "\"")
        return BrBr2Yield(_field_symbol(by["ratio"], Float64, eq,
                                        "br2-yield ratio"),
                          Float64(by["hi"]), form == "1-minus-yield")
    end
    error("geos_het_rates: \"", eq, "\": branch key \"", k, "\" not recognized")
end

"""Per-term gate: `"trop"`/`"strat"` regime strings (P2) or a Bool scenario
field (uptake family: SSA_is_Acid…)."""
function _parse_gate(x, eq::String)
    x === nothing && return :none
    s = String(x)
    s == "trop" && return :trop
    s == "strat" && return :strat
    return _field_symbol(s, Bool, eq, "gate")
end

function _parse_term(d, eq::String)
    allowed = ("surfaces", "gamma", "clear", "scale", "gate", "kheti",
               "cloud", "n2o5-inorgorg", "branch")
    extra = sort!(setdiff!(String.(collect(keys(d))), collect(allowed)))
    isempty(extra) || error("geos_het_rates: \"", eq, "\": term carries unknown ",
                            "key(s): ", join(extra, ", "))
    if haskey(d, "cloud")
        haskey(d, "surfaces") &&
            error("geos_het_rates: \"", eq, "\": term mixes cloud + surfaces")
        gate = _parse_gate(get(d, "gate", nothing), eq)
        cl = d["cloud"]
        setdiff!(String.(collect(keys(cl))), ["gamLiq", "gamIce", "brLiq", "brIce"]) |>
            isempty || error("geos_het_rates: \"", eq, "\": cloud keys must be ",
                             "gamLiq/gamIce/brLiq/brIce")
        return HetCloudTerm(_parse_gamma(cl["gamLiq"], eq),
                            _parse_gamma(cl["gamIce"], eq),
                            _parse_branch(cl["brLiq"], eq),
                            _parse_branch(cl["brIce"], eq), gate)
    elseif haskey(d, "n2o5-inorgorg")
        io = d["n2o5-inorgorg"]
        geom = String(io["geometry"])
        geom in ("SNA_ORG", "SSC") ||
            error("geos_het_rates: \"", eq, "\": n2o5-inorgorg geometry must ",
                  "be SNA_ORG|SSC, got \"", geom, "\"")
        mode = String(io["mode"])
        mode in ("hno3", "clno2") ||
            error("geos_het_rates: \"", eq, "\": n2o5-inorgorg mode must ",
                  "be hno3|clno2, got \"", mode, "\"")
        return HetN2O5Term(geom, mode, Float64(io["y-scale"]),
                           Bool(get(d, "clear", false)))
    end
    haskey(d, "surfaces") ||
        error("geos_het_rates: \"", eq, "\": term has no surfaces/cloud/n2o5-inorgorg")
    surfaces = Int[]
    for s in d["surfaces"]
        name = String(s)
        if name == "ACL"
            push!(surfaces, ACL_IDX)
        elseif haskey(_SURF_IDX, name)
            push!(surfaces, _SURF_IDX[name])
        else
            error("geos_het_rates: \"", eq, "\": unknown surface \"", name, "\"")
        end
    end
    gamma = haskey(d, "gamma") ? _parse_gamma(d["gamma"], eq) :
            GammaSpec(:const, (1.0, 0.0, 0.0, 0.0))
    scale = haskey(d, "scale") ?
            _field_symbol(d["scale"], Float64, eq, "scale") : :none
    gate = _parse_gate(get(d, "gate", nothing), eq)
    kheti = haskey(d, "kheti") ? Int(d["kheti"]) : 0
    # P2 widened the lookup table to 11 rows (1..6 uptake, 7..11 halide)
    kheti == 0 || 1 <= kheti <= 11 ||
        error("geos_het_rates: \"", eq, "\": kheti index must be 1..11, got ", kheti)
    branch = _parse_branch(get(d, "branch", 1.0), eq)
    return HetSurfaceTerm(surfaces, gamma, Bool(get(d, "clear", false)),
                          scale, gate, kheti, branch)
end

"""
    geos_het_handlers() -> Dict{String,Function}

Handler for the converter's `gc-het-uptake` reaction type, for
`load_mechanism(path; rate_type_handlers = geos_het_handlers())`.  Parses the
row's `het-params` (mw/mw-species/terms/gates/second-order) with loud
validation, returning a `GeosHetUptake` law.  All parameters stay CGS (the
units block's molec/cm³ convention); `second-order` names the PRESCRIBED
educt (a HetScenario.educt_conc key) — after the option-B freeze every row
is order 1, the uptaking gas its only reactant.
"""
function geos_het_handlers()
    D = Dict{String,Function}()
    D["gc-het-uptake"] = function (rxn, reactants, name_to_id, ctx)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") ||
            error("geos_het_rates: \"", eq, "\": gc-het-uptake row has no het-params")
        hp = rxn["het-params"]
        allowed = ("function", "mw", "mw-species", "terms", "gates", "second-order")
        extra = sort!(setdiff!(String.(collect(keys(hp))), collect(allowed)))
        isempty(extra) || error("geos_het_rates: \"", eq, "\": het-params carry ",
                                "unknown key(s): ", join(extra, ", "))
        fname = String(hp["function"])
        mw_species = String(hp["mw-species"])
        mw = Float64(hp["mw"])
        haskey(name_to_id, mw_species) ||
            error("geos_het_rates: \"", eq, "\": mw-species \"", mw_species,
                  "\" not in the phase")
        terms = HetTerm[_parse_term(t, eq) for t in hp["terms"]]
        gates = String.(get(hp, "gates", String[]))
        for g in gates
            g in ("troposphere", "stratosphere", "rh>=35") ||
                error("geos_het_rates: \"", eq, "\": unknown gate \"", g, "\"")
        end
        order = sum(values(reactants))
        order == 1 || error("geos_het_rates: \"", eq, "\": gc-het-uptake rows ",
                            "are order 1 after the option-B freeze (educts are ",
                            "prescribed scenario concentrations, not reactants); ",
                            "got ", order)
        second_order = haskey(hp, "second-order") ? String(hp["second-order"]) : nothing
        return GeosHetUptake(fname, mw_species, mw, gates, terms, second_order)
    end
    D["gc-het-halide-uptake"] = function (rxn, reactants, name_to_id, ctx)
        # same law, halide schema (het_halide.py HALIDE_TABLE): the Schwartz-γ
        # templates + branch grammar + Tlin-nomax; the row classes differ from
        # the uptake family in ONE way — gas educts (H2O/HCl/HBr/SO2) stay
        # state reactants (`state-second-order`, order 2) instead of being
        # prescribed scenario concentrations
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") ||
            error("geos_het_rates: \"", eq, "\": gc-het-halide-uptake row ",
                  "has no het-params")
        hp = rxn["het-params"]
        allowed = ("function", "mw", "mw-species", "terms", "gates",
                   "second-order", "state-second-order", "tail")
        extra = sort!(setdiff!(String.(collect(keys(hp))), collect(allowed)))
        isempty(extra) || error("geos_het_rates: \"", eq, "\": het-params carry ",
                                "unknown key(s): ", join(extra, ", "))
        fname = String(hp["function"])
        mw_species = String(hp["mw-species"])
        mw = Float64(hp["mw"])
        haskey(name_to_id, mw_species) ||
            error("geos_het_rates: \"", eq, "\": mw-species \"", mw_species,
                  "\" not in the phase")
        terms = HetTerm[_parse_term(t, eq) for t in hp["terms"]]
        gates = String.(get(hp, "gates", String[]))
        for g in gates
            g in ("troposphere", "stratosphere", "rh>=35") ||
                error("geos_het_rates: \"", eq, "\": unknown gate \"", g, "\"")
        end
        second_order = haskey(hp, "second-order") ?
                       String(hp["second-order"]) : nothing
        state_second_order = haskey(hp, "state-second-order") ?
                             String(hp["state-second-order"]) : nothing
        second_order === nothing || state_second_order === nothing || error(
            "geos_het_rates: \"", eq, "\": row carries BOTH second-order and ",
            "state-second-order — one educt flavor per row")
        tail = :none
        if haskey(hp, "tail")
            tail = _field_symbol(hp["tail"], Float64, eq, "tail")
            state_second_order !== nothing || error(
                "geos_het_rates: \"", eq, "\": tail without state-second-order ",
                "(the HOCl+SO2 rows' bisulfite fractions multiply kII)")
        end
        order = sum(values(reactants))
        if state_second_order !== nothing
            # reactants is keyed by SpeciesID (Int) — translate the name
            haskey(name_to_id, state_second_order) &&
                haskey(reactants, name_to_id[state_second_order]) || error(
                "geos_het_rates: \"", eq, "\": state-second-order educt \"",
                state_second_order, "\" is not a reactant of the equation")
            order == 2 || error(
                "geos_het_rates: \"", eq, "\": state-second-order rows keep ",
                "their educt — order 2 (gas + educt as state reactants); ",
                "got ", order)
        elseif second_order !== nothing
            order == 1 || error(
                "geos_het_rates: \"", eq, "\": second-order rows are order 1 ",
                "after the option-B freeze (aerosol educts are prescribed ",
                "scenario concentrations); got ", order)
        else
            error("geos_het_rates: \"", eq, "\": halide row carries neither ",
                  "second-order nor state-second-order")
        end
        return GeosHetUptake(fname, mw_species, mw, gates, terms, second_order,
                             state_second_order, tail)
    end
    D["gc-het-sulfate-seasalt"] = function (rxn, reactants, name_to_id, ctx)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") || error(
            "geos_het_rates: \"", eq, "\": gc-het-sulfate-seasalt row has no ",
            "het-params")
        hp = rxn["het-params"]
        allowed = ("function", "index", "mw", "mw-species", "surface",
                   "gamma", "second-order", "div-o3")
        extra = sort!(setdiff!(String.(collect(keys(hp))), collect(allowed)))
        isempty(extra) || error("geos_het_rates: \"", eq, "\": het-params carry ",
                                "unknown key(s): ", join(extra, ", "))
        fname = String(hp["function"])
        fname == "K_MT" || error(
            "geos_het_rates: \"", eq, "\": gc-het-sulfate-seasalt function ",
            "must be K_MT, got \"", fname, "\"")
        index = Int(hp["index"])
        1 <= index <= 6 || error("geos_het_rates: \"", eq, "\": K_MT index ",
                                 "must be 1..6, got ", index)
        mw_species = String(hp["mw-species"])
        mw = Float64(hp["mw"])
        haskey(name_to_id, mw_species) || error(
            "geos_het_rates: \"", eq, "\": mw-species \"", mw_species,
            "\" not in the phase")
        surf_name = String(hp["surface"])
        haskey(_SURF_IDX, surf_name) || error(
            "geos_het_rates: \"", eq, "\": unknown surface \"", surf_name, "\"")
        surface = _SURF_IDX[surf_name]
        gamma = Float64(hp["gamma"])
        haskey(hp, "second-order") || error(
            "geos_het_rates: \"", eq, "\": K_MT rows carry the prescribed ",
            "educt as second-order (option B)")
        educt = String(hp["second-order"])
        # the hand-authored table's pairing: the fine bin takes SALAAL, the
        # coarse bin SALCAL — reject a hand-edited mismatch loudly
        want_educt = surf_name == "SSA" ? "SALAAL" :
                     surf_name == "SSC" ? "SALCAL" : educt
        educt == want_educt || error(
            "geos_het_rates: \"", eq, "\": surface ", surf_name, " pairs with ",
            "educt ", want_educt, ", got ", educt)
        div_o3 = Bool(get(hp, "div-o3", false))
        order = sum(values(reactants))
        order == (div_o3 ? 2 : 1) || error(
            "geos_het_rates: \"", eq, "\": K_MT order is ", div_o3 ? 2 : 1,
            " after the option-B freeze (educt stripped from both sides; ",
            "div-o3 rows keep O3); got ", order)
        return GeosKMT(fname, index, mw_species, mw, surface, gamma, educt, div_o3)
    end
    D["gc-het-aqueous"] = function (rxn, reactants, name_to_id, ctx)
        # the FLAT converter shape (heterogeneous.py _extract_k_cld): type +
        # top-level `index`, NO het-params block — the whole family's physics
        # is literals in the kernel (P3 design: het-params only `index`)
        eq = String(rxn["equation"])
        haskey(rxn, "het-params") && error(
            "geos_het_rates: \"", eq, "\": gc-het-aqueous rows carry no ",
            "het-params (index only — schema drift, check the converter)")
        haskey(rxn, "index") || error(
            "geos_het_rates: \"", eq, "\": gc-het-aqueous row has no index")
        index = Int(rxn["index"])
        1 <= index <= 6 || error("geos_het_rates: \"", eq, "\": K_CLD index ",
                                 "must be 1..6, got ", index)
        order = sum(values(reactants))
        want = (2, 2, 1, 2, 1, 3)[index]
        order == want || error(
            "geos_het_rates: \"", eq, "\": K_CLD(", index, ") equation order ",
            "is ", want, " (native equations — SO2+H2O2 / SO2+O3 / SO2 / ",
            "CH2O+SO2 / HMS / HMS+OH+SO2); got ", order)
        return GeosKCld("K_CLD", index)
    end
    return D
end

# ═════════════════════════════════════════════════════════════════════════════
# The refresh layer (the law module owns its update protocol)
# ═════════════════════════════════════════════════════════════════════════════

"""Species whose state concentrations feed the refresh walk's c dict
(molec/cm³): the γ kernels read O3 (gam_o3_br, and GeosKMT's div-o3 gate);
the N2O5 reactor reads NIT/SALACL + NITs/SALCCL; every second-order row
reads its mw_species for the kIIR1Ltd guards (GeosKMT's γ cap too); the P2
`state-second-order` rows additionally read their gas educt (H2O/HCl/HBr/
SO2 — kept as state reactants, so kII's educt-side lifetime floor follows
the tracer).  The PRESCRIBED educts (option B) are scenario values, NOT
state reads.  Derived from the loaded laws — no name guessing;
absent-from-state names are simply missing from c (the kernels' own
get(c,·,0.0) reads 0: an eliminated or never-initialized tracer)."""
function geos_het_c_species(hets)
    names = String["O3", "NIT", "SALACL", "NITs", "SALCCL"]
    for h in hets
        # GeosKCld has no mw_species — its state reads are SO2 only (the
        # entry gate's v/v floor and row 6's ÷[SO2] compensation)
        h.kin isa GeosKCld ? push!(names, "SO2") : push!(names, h.kin.mw_species)
        if h.kin isa GeosHetUptake && h.kin.state_second_order !== nothing
            push!(names, h.kin.state_second_order)
        end
    end
    return unique(names)
end

"""    geos_het_layer(lb; scenario, dt = 60.0) -> (init, cb, tstops)

The gc-het refresh layer, owned by the LAW module (any driver can host it;
the mechanism + a scenario is all it needs).  From a lowered box carrying
GeosHetUptake / GeosKMT / GeosKCld rows (BoxCore.load_and_lower(...;
het_type = Union{GeosHetUptake,GeosKMT,GeosKCld})) and a scenario — a
`HetScenario` (constant) or a
Function `t -> HetScenario` (time-interpolated, evaluated at t=0 and once
per tick) — builds the whole zero-order-hold protocol over the parameters
symbolic_rate minted (shared walk with `_row_plan`; scenario inputs, branchy
γ values, gate factors, cloud scalars, reactor parts, k_K1 folds, and the
K_CLD chain's ~29 shared intermediates):

  `init(u0)`    -> Vector{Pair{Any,Float64}}: every parameter at t=0 computed
                  from u0 (the DiscreteCallback first fires at the END of the
                  first dt step — the explicit t=0 pass avoids a one-step
                  decay lag; het uptake runs day and night, so unlike
                  photolysis there is no benign all-zero first interval)
  `cb`          -> DiscreteCallback refreshing every parameter on the dt grid;
                  c maps the geos_het_c_species names to state concentrations
                  [molec/cm³] (u [mol/m³] × X = 6.02214076e17; missing/
                  eliminated species read as 0)
  `tstops(t_end)` -> Vector{Float64}: the dt grid through t_end

The scenario's T must equal the box temperature (the resistor reads the box
T parameter, set once by solve_run).  BoxCore.solve_run takes the triple as
`het_layer` and stays mechanism-generic (it never imports this module)."""
function geos_het_layer(lb; scenario, dt::Float64 = 60.0)
    isempty(lb.hets) &&
        error("geos_het_layer: no gc-het rows in the lowered box — load ",
              "with het_type = Union{GeosHetUptake,GeosKMT,GeosKCld}")
    scen_at = scenario isa Function ? scenario : (_ -> scenario)
    sys = lb.sys
    cspecies = geos_het_c_species(lb.hets)
    uidx = Dict(String(getname(u)) => i for (i, u) in enumerate(unknowns(sys)))
    # one (setter, value-fn) per DISTINCT minted name — shared params deduped
    # (same name, same value); a name the walk emits but the system lacks
    # means symbolic_rate and _row_plan diverged → loud error
    plans = Dict{Symbol,Any}()
    for h in lb.hets
        for (name, fn) in _row_plan(h.kin, h.j)
            haskey(plans, name) || (plans[name] = fn)
        end
    end
    setters = @NamedTuple{sym::Any, set::Any, fn::Any}[]
    for name in sort!(collect(keys(plans)))   # deterministic refresh order
        sym = get(lb.pindex, String(name), nothing)
        sym === nothing && error(
            "geos_het_layer: plan parameter ", name, " not in the lowered ",
            "system — the symbolic_rate/_row_plan walk diverged; reload the ",
            "mechanism")
        # sym feeds init's ODEProblem op pairs; set (the setp callable) feeds
        # the in-solve refresh — never the same object (a setp wrapper is not
        # a valid op key)
        push!(setters, (sym = sym, set = setp(sys, sym), fn = plans[name]))
    end
    X = ODE_X                       # mol/m³ -> molec/cm³
    init = function (u0)
        c0 = Dict{String,Float64}(nm => u0[nm] * X
                                  for nm in cspecies if haskey(u0, nm))
        sc0 = scen_at(0.0)
        return [row.sym => row.fn(sc0, c0) for row in setters]
    end
    apply! = function (integ)
        c = Dict{String,Float64}(nm => integ.u[uidx[nm]] * X
                                 for nm in cspecies if haskey(uidx, nm))
        sc = scen_at(integ.t)     # once per tick — time-interpolated scenario
        for row in setters
            row.set(integ, row.fn(sc, c))
        end
        return nothing
    end
    cb = DiscreteCallback((u, t, integ) -> iszero(mod(t, dt)),
                          apply!; save_positions = (false, false))
    tstops = t_end -> collect(0.0:dt:t_end)
    return (init = init, cb = cb, tstops = tstops)
end

end # module GeosHetRates
