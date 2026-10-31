# GeosHetRates.jl — GEOS-Chem heterogeneous `gc-het-uptake` rate family for
# ChemMechSim, as a STANDALONE extension module (the GeosRates.jl/WrfRates.jl
# pattern: no ChemMechSim source file is modified). Lives in the
# kpp-cantera-converter_geoschem repository; loads into any unmodified
# ChemMechSim via
#
#     include("GeosHetRates.jl"); using .GeosHetRates
#     mech = load_mechanism("fullchem_het.yaml";
#                           rate_type_handlers = geos_het_handlers())
#
# == Schema contract =========================================================
# The YAML `het-params` section is produced by the converter's hand-authored
# lookup table (kpp_cantera_converter/parsers/rate_registry/het_uptake.py —
# the module docstring there is the binding contract).  Per row:
#
#   mw / mw-species : the uptaking species' MW [g/mol] (srMw = sqrt(mw))
#   terms           : additive rate contributions —
#       {surfaces: [DU1..DU7,SUL,BKC,ORC,SSA,SSC,SLA,IIC,ACL], gamma: <form>,
#        clear?, scale: <field>?, gate: <field>?, kheti: <index>?}
#           each surface contributes Ars_L1k(xArea(S)·[ClearFr]·[scale],
#           xRadi(S), gamma, srMw); `kheti` replaces the sum with the direct
#           rate xArea(S)·KHETI_SLA(i); ACL = derived acidified fine sea-salt
#           surface (aClArea/aClRadi).
#       {cloud: {gamLiq, gamIce, brLiq, brIce}}
#           CloudHet entrainment-limited uptake (Holmes et al. 2019); branch
#           ratios are numbers or scenario fields (frac_Br_CldA/C/G).
#       {n2o5-inorgorg: {geometry: SNA_ORG|SSC, mode: hno3|clno2, y-scale},
#        clear?}
#           McDuffie 2018 reactor: k_tmp·(1−y·Y_ClNO2) [hno3] or k_tmp·y·Y_ClNO2
#           [clno2], k_tmp = Ars_L1k(ClearFr·SA, Rp, gamma, srMw).
#   gates           : "troposphere" (0 if stratBox) | "stratosphere" (0 unless
#                     stratBox) | "rh>=35" (0 unless RELHUM ≥ CRITRH)
#   second-order    : educt species name — the Fortran wraps the 1st-order k in
#                     kIIR1Ltd(C(gas), C(educt), k) (HET_MIN_LIFE 1e-3 s floor).
#
# Gamma forms ({"const": v} | {"T": [A,b]} | {"T2": [A,b0,b1,b2]} |
# {"Tlin": [a,b]} | {"day-night": [d,n]} | {"rh": [[r0,v0],[r1,v1]]} |
# {"rh-step": [s,lo,hi]} | {"ice-nat": [ice,nat]} | {"ref": field} |
# {"lin": [a, field]} | {"from": "gam-no3"|"gam-o3-br"|"epox", ...}).
#
# == The 4-kernel taxonomy ===================================================
# Everything above reduces to four physics kernels plus one schema flag
# (decision 2026-10-30; Fortran ground truth in parentheses):
#   1. ars_l1k       — Jacob 2000 resistor model     (rateLawUtilFuncs :77)
#   2. cloud_het     — entrainment-limited uptake     (rateLawUtilFuncs :142)
#   3. reactive gamma — gam_no3 / gam_o3_br / gam_epox
#                      (fullchem_RateLawFuncs :2982 / :3198 / :3305)
#   4. n2o5_inorgorg — Bertram&Thornton 2009 + McDuffie 2018 coating reactor
#                      (fullchem_RateLawFuncs :2697 + ClNO2_BT :2852)
# plus kIIR1Ltd (rateLawUtilFuncs :98) as the `second-order` schema flag.
#
# == Units / lowering ========================================================
# All evaluation is CGS exactly as the Fortran (cm, molec, s; areas cm²/cm³,
# radii cm, T K, NUMDEN molec/cm³): geos_het_k returns s⁻¹ for EVERY row
# (option B: the kIIR1Ltd fold of a second-order row returns the effective
# first-order rate with the prescribed educt concentration already folded
# in — see HetScenario.educt_conc).  Direction A step 2 lowers the law
# through its own ChemMechSim.symbolic_rate extension (the six gc-* gas-law
# seam, GeosRates.jl): the ars_l1k resistor lives IN the RHS over named
# default-0 scenario parameters (het_xArea_S, het_NUMDEN, …) that the law's
# refresh layer (geos_het_layer) writes on a dt grid.  All parameters
# default 0 — a layerless box is structurally zero-perturbation (γ=0 →
# area/Inf = 0, the float semantics of the Fortran γ<1e-30 guard).
#
# == Constants provenance ====================================================
# RSTARG/RGASLATM/AVO are GEOS-Chem PhysConstants values (the T-derived
# FOUR_R_T / EIGHT_RSTARG_T / FOUR_RGASLATM_T commonIncludeVars are assigned
# in the KPP-generated Update_RCONST, absent from this checkout).  FOUR_R_T
# multiplies Henry constants in M/bar, so it uses R in L·bar/(mol·K) =
# RSTARG/100; FOUR_RGASLATM_T pairs with HSTAR in mol/m³/atm (RGASLATM in
# L·atm/(mol·K) + the 1e-3 L→m³ fold in the Fortran).
#
# Tests: julia/test_geos_het_rates.jl — every one of the 27 functions
# recomputed at 4 sampled environmental states against independent Julia
# transcriptions of the Fortran bodies (including the 9 kernel-γ functions
# the Python suite defers here).

module GeosHetRates

import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData
using DynamicQuantities: @u_str
using ModelingToolkit: getname, unknowns, setp
using SciMLBase: DiscreteCallback

export GeosHetUptake, GeosKMT, HetScenario, GammaSpec, geos_het_handlers,
       geos_het_k, HET_SURFACES, ars_l1k, cloud_het, gam_no3, gam_o3_br,
       gam_epox, n2o5_inorgorg, kiir1_ltd,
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
halide concentrations (mol/L), the direct-rate lookup KHETI_SLA, the HO2
uptake scenario parameter gamma_HO2, and the aerosol-composition inputs of
the reactive-gamma kernels (OMOC ratios, H⁺ activity, molalities).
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
    # stratospheric liquid-aerosol direct-rate lookup KHETI_SLA(i), i = 1..6
    KHETI_SLA::Vector{Float64} = zeros(6)
    # scenario parameters
    gamma_HO2::Float64 = 0.2              # HO2 uptake coefficient [1]
    # halide concentrations [mol/L] (Get_Halide_SsaConc/CldConc)
    Cl_conc_SSA::Float64 = 5.5
    Cl_conc_SSC::Float64 = 5.5
    Br_conc_SSA::Float64 = 0.1
    Br_conc_SSC::Float64 = 0.1
    Br_conc_Cld::Float64 = 1.0e-3
    # Br in-cloud branch ratios [0-1] (frac_Br_CldA/C/G)
    frac_Br_CldA::Float64 = 0.2
    frac_Br_CldC::Float64 = 0.2
    frac_Br_CldG::Float64 = 0.6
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
# Gamma forms
# ═════════════════════════════════════════════════════════════════════════════

"""
    GammaSpec(kind, p, field, radius_field, water_field, do_scale, scale)

One γ form, parsed from the YAML dict (contract in het_uptake.py).  `kind` ∈
:const, :Texp, :T2, :Tlin, :daynight, :rh, :rhstep, :icenat, :ref, :lin,
:gam_no3, :gam_o3_br, :epox; `p` the kind's Float64 parameters (unused slots
0); `field` the scenario-field name for :ref/:lin and the bulk-concentration
field for the kernels; `radius_field`/`water_field` kernel inputs (:none when
absent); `do_scale` the epox HMML flag; `scale` the gam-no3 multiplier.
"""
struct GammaSpec
    kind::Symbol
    p::NTuple{4,Float64}
    field::Symbol
    radius_field::Symbol
    water_field::Symbol
    do_scale::Bool
    scale::Float64
end

GammaSpec(kind::Symbol, p::NTuple{4,Float64}=ntuple(_ -> 0.0, 4)) =
    GammaSpec(kind, p, :none, :none, :none, false, 1.0)

"γ evaluated at the scenario, for a surface with (area, radius) [CGS]; `c` is
 the species-concentration dict (molec/cm³) the kernels read (O3)."
function eval_gamma(g::GammaSpec, sc::HetScenario, c, mw::Float64,
                    area::Float64, radius::Float64)
    if g.kind === :const
        return g.p[1]
    elseif g.kind === :Texp
        return g.p[1] * exp(g.p[2] / sc.T)
    elseif g.kind === :T2
        return g.p[1] * exp(g.p[2] + g.p[3] / sc.T + g.p[4] / sc.T^2)
    elseif g.kind === :Tlin
        return max(g.p[1] * sc.T + g.p[2], 0.0)
    elseif g.kind === :daynight
        return sc.SUNCOS > 0.0 ? g.p[1] : g.p[2]
    elseif g.kind === :rh
        rh = sc.RELHUM
        rh <= g.p[1] && return g.p[2]
        rh >= g.p[3] && return g.p[4]
        return g.p[2] + (g.p[4] - g.p[2]) * (rh - g.p[1]) / (g.p[3] - g.p[1])
    elseif g.kind === :rhstep
        return sc.RELHUM < g.p[1] ? g.p[2] : g.p[3]
    elseif g.kind === :icenat
        return sc.natSurface ? g.p[2] : g.p[1]
    elseif g.kind === :ref
        return getproperty(sc, g.field)
    elseif g.kind === :lin
        return g.p[1] * getproperty(sc, g.field)
    elseif g.kind === :gam_no3
        water = getproperty(sc, g.water_field)
        return gam_no3(sc, area, radius, water, getproperty(sc, g.field), mw) *
               g.scale
    elseif g.kind === :gam_o3_br
        radius = g.radius_field === :none ? radius : getproperty(sc, g.radius_field)
        return gam_o3_br(sc, radius, getproperty(sc, g.field),
                         get(c, "O3", 0.0), mw)
    elseif g.kind === :epox
        return gam_epox(sc, sqrt(mw), g.do_scale)
    end
    error("geos_het_rates: unhandled gamma kind ", g.kind)
end

# ═════════════════════════════════════════════════════════════════════════════
# Terms
# ═════════════════════════════════════════════════════════════════════════════

abstract type HetTerm end

"Aerosol-surface term: Σ_S Ars_L1k(xArea(S)·[ClearFr]·[scale-field], xRadi(S),
γ, srMw), or the direct-rate lookup Σ_S xArea(S)·KHETI_SLA(kheti).  ACL = bin
15 (aClArea/aClRadi)."
struct HetSurfaceTerm <: HetTerm
    surfaces::Vector{Int}
    gamma::GammaSpec
    clear::Bool
    scale_field::Symbol    # :none or a scenario Float64 field
    gate_field::Symbol     # :none or a scenario Bool field
    kheti::Int             # 0 = none, else KHETI_SLA index
end

"Cloud term: CloudHet(sc, srMw, γ_liq, γ_ice, br_liq, br_ice) with branch
ratios as numbers or scenario fields."
struct HetCloudTerm <: HetTerm
    gamLiq::GammaSpec
    gamIce::GammaSpec
    brLiq::Union{Float64,Symbol}
    brIce::Union{Float64,Symbol}
end

"N2O5 coating term: k_tmp·(1−y·Y_ClNO2) [mode=\"hno3\"] or k_tmp·y·Y_ClNO2
[mode=\"clno2\"], k_tmp = Ars_L1k([ClearFr·]SA, Rp, γ, srMw) over the
N2O5_InorgOrg reactor of the given geometry."
struct HetN2O5Term <: HetTerm
    geometry::String       # "SNA_ORG" | "SSC"
    mode::String           # "hno3" | "clno2"
    y_scale::Float64
    clear::Bool
end

function _term_k(t::HetSurfaceTerm, sc::HetScenario, c, mw::Float64)
    t.kheti > 0 && return sum(sc.xArea[i] * sc.KHETI_SLA[t.kheti] for i in t.surfaces)
    t.gate_field !== :none && !getproperty(sc, t.gate_field) && return 0.0
    area_scale = t.clear ? sc.ClearFr : 1.0
    t.scale_field !== :none && (area_scale *= getproperty(sc, t.scale_field))
    k = 0.0
    for i in t.surfaces
        area, radius = _surface(sc, i)
        gamma = eval_gamma(t.gamma, sc, c, mw, area, radius)
        k += ars_l1k(sc, area * area_scale, radius, gamma, sqrt(mw))
    end
    return k
end

function _term_k(t::HetCloudTerm, sc::HetScenario, c, mw::Float64)
    br_liq = t.brLiq isa Symbol ? getproperty(sc, t.brLiq) : t.brLiq
    br_ice = t.brIce isa Symbol ? getproperty(sc, t.brIce) : t.brIce
    gam_liq = eval_gamma(t.gamLiq, sc, c, mw, sc.aLiq, sc.rLiq)
    gam_ice = eval_gamma(t.gamIce, sc, c, mw, sc.aIce, sc.rIce)
    return cloud_het(sc, sqrt(mw), gam_liq, gam_ice, br_liq, br_ice)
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
    GeosHetUptake(function_name, mw_species, mw, gates, terms, second_order)

The `gc-het-uptake` kinetics law: parsed het-params + the schema evaluator.
Lowers through its own `ChemMechSim.symbolic_rate` extension (direction A
step 2 — the six gc-* gas-law seam in GeosRates.jl): the rate-law expression
lives IN the RHS over named default-0 scenario parameters that the law's
refresh layer (`geos_het_layer`) writes on a dt grid from a `HetScenario` +
concentrations.  `second_order` is the PRESCRIBED educt's scenario-dict key
(`nothing` on order-1 rows; option B — the educt left the equation at freeze
time, its concentration comes from HetScenario.educt_conc).
"""
struct GeosHetUptake <: AbstractKinetics
    function_name::String
    mw_species::String
    mw::Float64
    gates::Vector{String}
    terms::Vector{HetTerm}
    second_order::Union{String,Nothing}
end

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
    t.kheti > 0 && return sum(_rp(_area_name(i)) * _rp(Symbol("het_kheti_", t.kheti))
                              for i in t.surfaces)
    gate = t.gate_field !== :none ? _rp(Symbol("k_", j, "_gf", ti)) : 1.0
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
    return gate * s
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

Direction A step 2: the rate law INSIDE the RHS.  Two row classes:

* order-1 rows (52): `k_{j}_on · Σ_terms · mass_action` — each surface term
  is the ars_l1k resistor over named scenario parameters and the box T
  parameter; smooth γ forms (const/T/T2) inline; branchy or state-reactive γ
  (Tlin, day-night, rh, rh-step, ice-nat, ref, lin, gam-no3, gam-o3-br,
  epox) and whole cloud terms resolve per refresh tick into their own
  default-0 parameters; kheti terms stay pure parameter arithmetic.
* `second-order` rows (10): `k_{j}_K1 · mass_action` — option B: the educt
  is a prescribed scenario concentration, so the kIIR1Ltd fold (guards
  included) resolves per tick into the effective first-order rate k_K1.
  Its guards read the STATE gas concentration, which varies within a step,
  so they cannot enter the RHS.

Every minted parameter defaults 0 → a layerless box is structurally
zero-perturbation.  The scenario's T must equal the box temperature (the
resistor reads ctx.T).
"""
function ChemMechSim.symbolic_rate(kin::GeosHetUptake, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error(
        "symbolic_rate(GeosHetUptake): the resistor needs the T parameter, ",
        "but the box has none (", kin.function_name, ")")
    ctx.order == 1 || error(
        "symbolic_rate(GeosHetUptake): order-1 rows only after the option-B ",
        "freeze (educts are scenario concentrations); got order ", ctx.order,
        " on ", kin.function_name)
    j = ctx.j
    if kin.second_order !== nothing
        return _rp(Symbol("k_", j, "_K1")) *
               ChemMechSim._mass_action(rx.reactants, ctx.cvar)
    end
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
    if t.kheti > 0
        for i in t.surfaces
            push!(out, _area_name(i) =>
                  ((sc, c) -> _surface(sc, i)[1]))
        end
        push!(out, Symbol("het_kheti_", t.kheti) =>
              ((sc, c) -> sc.KHETI_SLA[t.kheti]))
        return
    end
    t.gate_field !== :none &&
        push!(out, Symbol("k_", j, "_gf", ti) =>
              ((sc, c) -> getproperty(sc, t.gate_field) ? 1.0 : 0.0))
    t.clear && push!(out, :het_ClearFr => ((sc, c) -> sc.ClearFr))
    t.scale_field !== :none &&
        push!(out, Symbol("het_", t.scale_field) =>
              ((sc, c) -> getproperty(sc, t.scale_field)))
    push!(out, :het_NUMDEN => ((sc, c) -> sc.NUMDEN))
    if _gamma_sym(t.gamma, 1.0) === nothing       # branchy/reactive γ → param
        for i in t.surfaces
            push!(out, Symbol("k_", j, "_g", ti, "_", _surf_tag(i)) =>
                  ((sc, c) -> eval_gamma(t.gamma, sc, c, mw, _surface(sc, i)...)))
        end
    end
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
    geos_het_k(kin, sc, c) -> k [s⁻¹]

Evaluate the row's rate constant at scenario `sc` with concentrations `c`
(Dict name → molec/cm³; kernels read O3 and the N2O5-reactor NIT/SALACL/
NITs/SALCCL entries).  EVERY row returns the effective FIRST-order rate
[s⁻¹] (option B): `second-order` rows fold their PRESCRIBED educt
concentration (HetScenario.educt_conc, molec/cm³) through kIIR1Ltd —
kII(c_gas, c_educt, k1)·c_educt, guards included — so the educt never
appears as a state reactant.
"""
function geos_het_k(kin::GeosHetUptake, sc::HetScenario, c)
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
    # allowed keys = the 11 forms + the kernel sub-keys (scale/water/conc/
    # radius/do-scale pair with "from"; "@raw" is resolved extractor-side and
    # never reaches YAML)
    out_keys = ("const", "T", "T2", "Tlin", "day-night", "rh", "rh-step",
                "ice-nat", "ref", "lin", "from", "scale", "water", "conc",
                "radius", "do-scale")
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
        else
            error("geos_het_rates: \"", eq, "\": unknown gamma kernel \"", f, "\"")
        end
    end
    error("geos_het_rates: \"", eq, "\": gamma form not recognized: ", d)
end

_gerr(eq, key, n) = error("geos_het_rates: \"", eq, "\": gamma ", key,
                          " form must have ", n, " values")

# scenario fields the schema may reference by name (loud on drift)
const _FLOAT_FIELDS = Set{Symbol}(Symbol.((
    "gamma_HO2", "Cl_conc_SSA", "Cl_conc_SSC", "Br_conc_SSA", "Br_conc_SSC",
    "Br_conc_Cld", "frac_Br_CldA", "frac_Br_CldC", "frac_Br_CldG",
    "f_Acid_SSA", "f_Acid_SSC", "f_Alk_SSA", "f_Alk_SSC",
    "AWATER_FINE", "AWATER_COARSE", "rLiq", "rIce")))
const _BOOL_FIELDS = Set{Symbol}(Symbol.((
    "SSA_is_Acid", "SSC_is_Acid", "SSA_is_Alk", "SSC_is_Alk")))

function _field_symbol(name::AbstractString, ::Type{T}, eq::String, where_) where T
    sym = Symbol(name)
    valid = T === Bool ? sym in _BOOL_FIELDS : sym in _FLOAT_FIELDS
    valid || error("geos_het_rates: \"", eq, "\": ", where_, " references ",
                   "unknown scenario field \"", name, "\"")
    return sym
end

function _parse_term(d, eq::String)
    allowed = ("surfaces", "gamma", "clear", "scale", "gate", "kheti",
               "cloud", "n2o5-inorgorg")
    extra = sort!(setdiff!(String.(collect(keys(d))), collect(allowed)))
    isempty(extra) || error("geos_het_rates: \"", eq, "\": term carries unknown ",
                            "key(s): ", join(extra, ", "))
    if haskey(d, "cloud")
        haskey(d, "surfaces") &&
            error("geos_het_rates: \"", eq, "\": term mixes cloud + surfaces")
        cl = d["cloud"]
        setdiff!(String.(collect(keys(cl))), ["gamLiq", "gamIce", "brLiq", "brIce"]) |>
            isempty || error("geos_het_rates: \"", eq, "\": cloud keys must be ",
                             "gamLiq/gamIce/brLiq/brIce")
        _br(x) = x isa AbstractString ?
                 _field_symbol(x, Float64, eq, "cloud br") : Float64(x)
        return HetCloudTerm(_parse_gamma(cl["gamLiq"], eq),
                            _parse_gamma(cl["gamIce"], eq),
                            _br(cl["brLiq"]), _br(cl["brIce"]))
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
    gate = haskey(d, "gate") ? _field_symbol(d["gate"], Bool, eq, "gate") : :none
    kheti = haskey(d, "kheti") ? Int(d["kheti"]) : 0
    kheti == 0 || 1 <= kheti <= 6 ||
        error("geos_het_rates: \"", eq, "\": kheti index must be 1..6, got ", kheti)
    return HetSurfaceTerm(surfaces, gamma, Bool(get(d, "clear", false)),
                          scale, gate, kheti)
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
    return D
end

# ═════════════════════════════════════════════════════════════════════════════
# The refresh layer (the law module owns its update protocol)
# ═════════════════════════════════════════════════════════════════════════════

"""Species whose state concentrations feed the refresh walk's c dict
(molec/cm³): the γ kernels read O3 (gam_o3_br, and GeosKMT's div-o3 gate);
the N2O5 reactor reads NIT/SALACL + NITs/SALCCL; every second-order row
reads its mw_species for the kIIR1Ltd guards (GeosKMT's γ cap too).  The
PRESCRIBED educts (option B) are scenario values, NOT state reads.  Derived
from the loaded laws — no name guessing; absent-from-state names are simply
missing from c (the kernels' own get(c,·,0.0) reads 0: an eliminated or
never-initialized tracer)."""
function geos_het_c_species(hets)
    unique(vcat(["O3", "NIT", "SALACL", "NITs", "SALCCL"],
                String[h.kin.mw_species for h in hets]))
end

"""    geos_het_layer(lb; scenario, dt = 60.0) -> (init, cb, tstops)

The gc-het refresh layer, owned by the LAW module (any driver can host it;
the mechanism + a scenario is all it needs).  From a lowered box carrying
GeosHetUptake and/or GeosKMT rows (BoxCore.load_and_lower(...;
het_type = Union{GeosHetUptake,GeosKMT})) and a scenario — a `HetScenario`
(constant) or a
Function `t -> HetScenario` (time-interpolated, evaluated at t=0 and once
per tick) — builds the whole zero-order-hold protocol over the parameters
symbolic_rate minted (shared walk with `_row_plan`; scenario inputs, branchy
γ values, gate factors, cloud scalars, reactor parts, k_K1 folds):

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
              "with het_type = Union{GeosHetUptake,GeosKMT}")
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
    X = 6.02214076e17               # mol/m³ -> molec/cm³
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
