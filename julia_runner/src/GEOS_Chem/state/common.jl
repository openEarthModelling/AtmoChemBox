# —— surface bins (Fortran aerosol indices 1..14; rateLawUtilFuncs.F90) ————————
const HET_SURFACES = ("DU1", "DU2", "DU3", "DU4", "DU5", "DU6", "DU7",
                      "SUL", "BKC", "ORC", "SSA", "SSC", "SLA", "IIC")
const ACL_IDX = 15                        # derived acidified fine sea-salt Cl surface
const _SURF_IDX = Dict{String,Int}(s => i for (i, s) in enumerate(HET_SURFACES))

# —— constants (PhysConstants / fullchem_RateLawFuncs.F90) ————————————————————
const HET_MIN_LIFE = 1.0e-3               # s (rateLawUtilFuncs.F90:30)
const HET_MIN_RATE = 1.0e3                # 1/HET_MIN_LIFE
const CRITRH       = 35.0                 # % (fullchem_RateLawFuncs.F90:62)
const RH_50        = 50.0                 # % RH_50_PERCENT (14.8.0 :64) — SO2uptkby*
const CON_ATM_BAR  = 1.0 / 1.01325        # bar/atm (:65)
const INV_T298     = 1.0 / 298.15         # 1/K (:68)
const RSTARG       = 8.31446              # J/(mol·K) — EIGHT_RSTARG_T (SI)
const RGASLATM     = 8.206e-2             # L·atm/(mol·K) — FOUR_RGASLATM_T
const R_LBAR       = RSTARG / 100.0       # L·bar/(mol·K) — FOUR_R_T (H_X is M/bar)
const AVO          = 6.022140857e23       # molec/mol
const AIRMW_GEOS   = 28.9644              # g/mol dry air (physconstants.F90:26)

# ChemMechSim lowers the ODE in mol/m³ and _mass_action is a pure product
# ∏c^ν, so a CGS row constant multiplying an order-N mass action must carry
# the factor ODE_X^(N-1) (the same per-order fold the gas-phase GEOS_Chem_Gas
# laws apply at load via convert_afactor; BoxCore's solve_run contract
# assigns the fold to the law, not the driver).  Order-1 rows are exempt —
# k_CGS ≡ k_SI numerically, which is why the prescribed-educt rows and the
# uptake inline resistor never needed it.  geos_chem_het_k stays pure CGS (the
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
    # ——— pH-value semantics (2026-11-03, segment ⑤b of the statechain): ————
    # phCloud/phSSA1/phSSA2 carry the Fortran MEMBERS' semantics — pH VALUES
    # (State_Chm%pHCloud / pHSSA(:) = AteAeropH, SetStateHet HSF:210-211), NOT
    # H⁺ concentrations.  Two consumers, both Fortran-exact under this flip:
    # (1) Gam_ClNO2's `ph` slot (all `ph:`-wired YAML rows) receives the raw
    #     member — the Fortran call sites pass pHCloud/pHSSA into that slot,
    #     so its `ph >= 2.0` Cl-path cutoff is a pH-value comparison (cloud
    #     pH 3.04 KILLS the cloud Cl path; the AteAeropH-unfilled box's
    #     pHSSA = 0 keeps the surface path open);
    # (2) kcld's chain converts: H⁺ = 10^(-phCloud) (HSF:213's H_conc_LCl
    #     form).  Default 5.6 = Init_State_Chm's pHCloud; the statechain
    #     overrides it every tick (gate-on −log10(HPLUS) SCF:1259, gate-off
    #     the SCF:1006 entry zeroing 0.0).
    phCloud::Float64 = 5.6              # pH value (State_Chm%pHCloud member)
    phSSA1::Float64 = 0.0               # pH value (AteAeropH(1), box-unfilled → 0)
    phSSA2::Float64 = 0.0               # pH value (AteAeropH(2), box-unfilled → 0)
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
    # ~1e-7..1e-6.  FC reuses CldFr; cloud H⁺ = 10^(-phCloud) (pH-value
    # field — see the phCloud block above).
    LWC::Float64   = 0.0
    P_atm::Float64 = 1.0                  # total pressure [atm] (AQCHEM_SO2's P)
    MnII::Float64  = 0.0                  # dissolved Mn(II) [mol/L]
    FeIII::Float64 = 0.0                  # dissolved Fe(III) [mol/L]
    # ——— P4 14.8.0 fields (2026-11-01; the SO2 multiphase inputs) —————————
    # the SO2uptkby* uptake γ's (SUL+ORC aerosol, gated rh>=50 — a scenario
    # owns their derivation: γ_SO2_TMI reads the transition-metal budget,
    # the oxidant γ's their aerosol-water chemistry; defaults 0 → the ars
    # γ guard gives structural zeros, the layerless box stays ZP)
    gamma_SO2_TMI::Float64   = 0.0
    gamma_SO2_H2O2::Float64  = 0.0
    gamma_SO2_O3::Float64    = 0.0
    gamma_SO2_NO2::Float64   = 0.0
    gamma_SO2_CH2O::Float64  = 0.0
    # the two so2-mp scenario params (SetHetState's AEROSOL channel,
    # 14.8.0 HetStateFuncs :717-731 — NO 0.7 cloud scavenging and AEROSOL H⁺,
    # unlike the K_CLD(5) cloud twin; a scenario derives them, the law is
    # pure passthrough; defaults 0 → structural zero)
    KaqHMS::Float64  = 0.0    # [1/s]           HMS acid decomposition (HMSDecomp)
    KaqHMS2::Float64 = 0.0    # [cm³/molec/s]   HMS + OH (HMSOxidation)
    # prescribed second-order educt concentrations [molec/cm³] (option B,
    # 2026-10-31): the educt species (H2O, SALACL, HCl, …) LEFT the uptake
    # equations at freeze time — GEOS-Chem's box semantics, where the
    # aerosol/halide reservoir is external to the gas-phase ODE, never a
    # debited reactant (a kept-but-prescribed educt would drain the tracer
    # below zero from its zero X_INIT).  geos_chem_het_k folds this concentration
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
    # ——— Gap-3 statechain fields (2026-11-03; the SET_SO2 derivation inputs) —
    # QL/QICE are the State_Met grid-box water contents [kg H₂O/kg air] the
    # derivation chain consumes (SCF's LWC; Cld_Params' condensate volumes) —
    # explicitly NOT aLiq/aIce, which stay the DERIVED cloud SURFACE AREAS
    # [cm²/cm³] the cloud kernels read (terms.jl:255, kernels.jl:81); the box
    # timeline feeds them from its aLiq/aIce columns (glue :316-317).  In this
    # box the input columns (1e-6/1e-7) numerically equal the old frozen
    # area literals — the statechain re-derives the areas on top of them.
    # Defaults are documented placeholders.
    QL::Float64 = 1.0e-6
    QICE::Float64 = 1.0e-7
    # box-constant tracer concentrations [molec/cm³] the chain reads as
    # aerosol/aqueous-phase inputs (SO4, SO4s, HMS, HCl, HNO3, …) — species
    # that have no KPP reactions of their own; an absent key reads 0
    chain_conc::Dict{String,Float64} = Dict()
end

"""Rebuild the immutable @kwdef HetScenario with `kw...` fields overridden
(merged NamedTuple splatted into the constructor).  Module-owned since Gap 3
Task 4 (2026-11-03) — `statechain` composes derived fields through it; the
het_box driver's scenario machine (het/scenarios.jl, 2026-11-05) composes
its diurnal/so2mp overlays through it too."""
function with_overrides(base::HetScenario; kw...)
    fields = NamedTuple{fieldnames(typeof(base))}(
        ntuple(i -> getfield(base, i), fieldcount(typeof(base))))
    return HetScenario(; merge(fields, values(kw))...)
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
# Shared aqueous-physics substrate — moved verbatim from het/kernels.jl
# (restructure stage ②a, 2026-11-05).  Fortran role: the rateLawUtilFuncs
# shared utils (:419/:434), solved once for BOTH the reactive-γ kernels
# (het/kernels.jl, het/gammas.jl) and the SET_SO2 state chain's γ_SO2
# terms (state/so2_chain.jl).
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
