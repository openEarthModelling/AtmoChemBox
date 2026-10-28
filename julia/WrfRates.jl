# WrfRates.jl — WRF-Chem KPP rate-law family for ChemMechSim, as a STANDALONE
# extension module. Lives in the kpp-cantera-converter_geoschem repository; loads
# into any unmodified ChemMechSim via
#
#     include("WrfRates.jl"); using .WrfRates
#
# No ChemMechSim source file is modified. Three extension mechanisms are used, all
# documented Julia behavior:
#   1. NEW types + NEW generic-function methods (symbolic_rate / needs_T / paramspec /
#      body / wrf photolysis paramspec) — plain open extension.
#   2. rate_type_handlers OVERRIDES for the built-in `three-body` and `falloff` YAML
#      parsers (load_mechanism's documented override contract), adding Cantera
#      `default-efficiency` support used by the converter's catalytic-species
#      three-body workaround.
#   3. One same-signature method replacement: `ChemMechSim._parse_terms` gains `_`
#      in the species-name character class (WRF names like O1D_CB4). Julia replaces
#      the method with a warning; late binding makes the module's own `_parse_equation`
#      call sites pick it up.
#
# Rate families (each matches one Fortran body, verified against the WRF sources):
#   WrfTroeFc      — fixed-Fc Troe/Lindemann falloff: RJPL, RALKE, TROE, TROEE,
#                    TROEMS, TROEEMS, JPL_TROE, FALL, F2, usr23, usr24
#                    (F = Fc^(1/(1+(log10(Pr)/N)²)); a TROEE-type outer Arrhenius
#                    factor is absorbed into BOTH limits — Pr is invariant, exact)
#   WrfChemAct     — Troe + chemical activation (racm_soa_vbs k57 / racm_soa_vbs_het
#                    k63, CO+OH): the activation numerator carries NO [M] — the
#                    Fortran folds it into Pr_act only (kinf_act /[M])
#   WrfDransfield  — TROE2 (Dransfield 1999 OH+NO2, Pr-dependent N)
#   WrfEP2         — additive thermal + Lindemann-saturating term (EP2, RHNO3,
#                    RK_HO_HNO3, usr5)
#   WrfEP3         — additive thermal + [bath]-linear term (EP3, RK_2HO2, RK_2HO2_H2O,
#                    RK_CO_HO, usr8, wrfh2o; bath = total air or a named species)
#   WrfPeroxy      — RO2 cross-reaction matrix row (cbmz peroxy())
#   WrfKeff / WrfKeff2 / WrfVbsYield — NUME/DEN NOx-branching-weighted rates
#   WrfUsr9H2O     — HO2+HO2+H2O with 1/[H2O] factor (usr9; EXTERNAL-ENV input)
#   WrfHo2Ho2H2O   — (RX1+RX2·M)(1+RX3·[H2O]) (RHO2HO2 / usr_HO2_HO2, Christensen 2002)
#   WrfK46         — k0 + k2·k3/(k2+k3), T-only rational Arrhenius
#   WrfPhotolysis  — host-supplied J channel(s) with scales + min() cap; materializes
#                    one s⁻¹ A-parameter the driver updates
#   SigmoidBranching — MCM/WRF sigmoid branching pairs
#   TunnelingArrhenius — MCM 1,5-H-shifts: k = A·T^b·exp(−Ea/T)·exp(C/T³) (the
#                    exp(C/T³) quantum-tunneling correction; order-1 CGS s⁻¹)
#
# All Arrhenius bodies except TunnelingArrhenius use the T_ref-normalized
# dimensionless form A·(T/T_ref)^b·exp(−θ/T) with b a PLAIN Float64 (Symbolics
# has no Num^Symbol), the same rounding rationale as ChemMechSim's built-in
# falloff lowering; TunnelingArrhenius keeps MCM's raw T^b (no T_ref). Numeric
# counterparts `wrf_k(...)` are the single-definition formulas for tests and
# RCONST-grid validation against the original Fortran.

module WrfRates

using DynamicQuantities: @u_str
import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData, convert_afactor,
                   afactor, ktemp, kvalue, plain

export WrfArrLimit, WrfTroeFc, WrfChemAct, WrfDransfield, WrfEP2, WrfEP3, WrfPeroxy,
       WrfKeff, WrfKeff2, WrfVbsYield, WrfUsr9H2O, WrfHo2Ho2H2O, WrfK46,
       WrfPhotolysis, SigmoidBranching, TunnelingArrhenius, wrf_rate_handlers, wrf_k

# Pr/bcrit floor: solver overshoot can drive a trace species negative, and
# log10(Pr<0) = NaN would kill the step. Pr is a positive ratio by construction;
# the floor keeps the broadening factor smooth (F ≈ Fc) at the degenerate end.
const _WRF_PR_FLOOR = 1.0e-30

# —— canonical Arrhenius limit (A referenced to 300 K) ————————————————————————
"""`WrfArrLimit(A, b, EaK)`: k(T) = A·(T/300)^b·exp(−EaK/T); A in canonical m-mol-s
units for its physical order, EaK in Kelvin (the KPP/WRF R=1 convention)."""
struct WrfArrLimit
    A::Float64
    b::Float64
    EaK::Float64
end

(k::WrfArrLimit)(T::Real) = k.A * (T / 300.0)^k.b * exp(-k.EaK / T)

"Symbolic A·(T/T_ref)^b·exp(−θ/T) with unit-bearing params; `ord` = the limit's
physical order. The exponent b is a PLAIN number (Symbolics has no Num^Symbol)."
function _wrf_limit_sym(ctx, tag::String, lim::WrfArrLimit, ord::Real, Tref)
    A = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_A"), lim.A, ChemMechSim._k_unit(ord, 0.0))
    θ = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_theta"), lim.EaK, u"K")
    return A * (ctx.T / Tref)^lim.b * exp(-θ / ctx.T)
end

# —— rate-law structs —————————————————————————————————————————————————————————

"""
    WrfTroeFc(low, high, Fc, N)

Fixed-center Troe falloff: k = kinf·Pr/(1+Pr)·Fc^(1/(1+(log10(Pr)/N)²)),
Pr = k0(T)·[M]/kinf(T), [M] = total concentration. Covers RJPL/RALKE/TROE/TROEE/
TROEMS/TROEEMS/JPL_TROE/FALL (N=1), F2 (N=CN), usr23, usr24.
"""
struct WrfTroeFc <: AbstractKinetics
    low::WrfArrLimit
    high::WrfArrLimit
    Fc::Float64
    N::Float64
end

"""
    WrfChemAct(low, high, Fc, act, act_kinf, N)

Troe falloff PLUS a chemical-activation limb (racm_soa_vbs k57 / racm_soa_vbs_het
k63, CO+OH[+M]): k = kinf·Pr/(1+Pr)·F(Pr) + kact(T)/(1+Pr_act)·F(Pr_act) with the
same fixed-center broadening F(x) = Fc^(1/(1+(log10(x)/N)²)), Pr = k0(T)·[M]/kinf(T),
Pr_act = kact(T)·[M]/kinf_act(T). The activation numerator carries NO [M] — the
Fortran folds it into Pr_act only (kinf_T' = 2.9e9·(300/T)^-6.1/[M]) — unlike the
textbook k0[M]/(1+Pr)·F form: the activation-channel rate constant is first-order
at zero pressure (→ kact) and vanishes at high pressure (→ 0).
"""
struct WrfChemAct <: AbstractKinetics
    low::WrfArrLimit        # k0: Troe low-pressure limit (canonical order+1)
    high::WrfArrLimit       # kinf: Troe high-pressure limit (canonical order)
    Fc::Float64
    act::WrfArrLimit        # kact: activation numerator, an order-2 rate constant
    act_kinf::WrfArrLimit   # kinf_act: activation ratio denominator (canonical s⁻¹)
    N::Float64
end

"""
    WrfDransfield(beta, k0, k0b, kinf, Tc)

TROE2 — Dransfield et al. 1999 real-Troe for OH+NO2(+M):
k0t = k0·(T/300)^k0b; bcrit = β·[M]·k0t/kinf; Trat = T/Tc;
dN = sign(0.1 − 0.26058·Trat, 1 − bcrit); N = 0.75 + 0.55155·Trat;
Bx = (log10(bcrit) − 0.12)/(N + dN); F = exp(−Trat/(1+Bx²));
k = k0t·(β·[M]/(1+bcrit))·F.
"""
struct WrfDransfield <: AbstractKinetics
    beta::Float64
    k0::Float64
    k0b::Float64
    kinf::Float64
    Tc::Float64
end

"EP2/RHNO3/RK_HO_HNO3/usr5: k = a0·e^(−c0/T) + [a3·e^(−c3/T)·M]/(1 + a3·e^(−c3/T)·M/(a2·e^(−c2/T)))."
struct WrfEP2 <: AbstractKinetics
    a0::Float64; c0::Float64
    a2::Float64; c2::Float64
    a3::Float64; c3::Float64
end

"EP3/RK_2HO2/usr8/N2O5+H2O: k = a1·(T/300)^b1·e^(−c1/T) + a2·(T/300)^b2·e^(−c2/T)·[bath]."
struct WrfEP3 <: AbstractKinetics
    a1::Float64; b1::Float64; c1::Float64
    a2::Float64; b2::Float64; c2::Float64
    bath::Union{SpeciesID,Nothing}
end

"CBMZ peroxy() matrix row: factor = Σ_J A_KJ·e^(+B_KJ/T)·[X_J] (negative activation)."
struct WrfPeroxy <: AbstractKinetics
    row::Int
    species::Vector{SpeciesID}
    adiag::Vector{Float64}
    bdiag::Vector{Float64}
    a13::Union{Float64,Nothing}
    b13::Union{Float64,Nothing}
end

"Keff: k = A0·e^(−B0/T)·(T/300)^C0 · (y1·w + y2·(1−w)), w = [NUME]/([NUME]+[DEN]+ε)."
struct WrfKeff <: AbstractKinetics
    A0::Float64; B0::Float64; C0::Float64
    y1::Float64; y2::Float64
    nume::SpeciesID; den::SpeciesID
end

"Keff2: k = C0·(y1·w + y2·(1−w)) — branch weight without an Arrhenius factor (T-free)."
struct WrfKeff2 <: AbstractKinetics
    C0::Float64; y1::Float64; y2::Float64
    nume::SpeciesID; den::SpeciesID
end

"vbs_yield × prefactor: k = prefactor·(αhi·B + αlo·(1−B))·mw_ratio (T-free)."
struct WrfVbsYield <: AbstractKinetics
    prefactor::Float64
    alpha_hi::Float64; alpha_lo::Float64; mw_ratio::Float64
    nume::SpeciesID; den::SpeciesID
end

"""
    WrfUsr9H2O(ko, ko_ea, kinf, kinf_ea, fc, fc_ea, h2o)

usr9 — HO2+HO2+H2O with the inverse-water factor (EXTERNAL-ENV input: the rate reads
the H2O concentration at eval time): k = (ko·e^(−ko_ea/T) + kinf·e^(−kinf_ea/T)·[M]) ·
(1/[H2O] + fc·e^(−fc_ea/T)). The Fortran `if (c_h2o > 0)` guard is honored by the
driver holding [H2O] > 0.
"""
struct WrfUsr9H2O <: AbstractKinetics
    ko::Float64; ko_ea::Float64
    kinf::Float64; kinf_ea::Float64
    fc::Float64; fc_ea::Float64
    h2o::SpeciesID
end

"RHO2HO2 / usr_HO2_HO2 (Christensen 2002): k = (rx1·e^(−rx1_ea/T) + rx2·e^(−rx2_ea/T)·[M]) · (1 + rx3·e^(−rx3_ea/T)·[H2O])."
struct WrfHo2Ho2H2O <: AbstractKinetics
    rx1::Float64; rx1_ea::Float64
    rx2::Float64; rx2_ea::Float64
    rx3::Float64; rx3_ea::Float64
    h2o::SpeciesID
end

"k46 — T-only rational Arrhenius: k = k0·e^(−k0_ea/T) + k2k3/(k2+k3)."
struct WrfK46 <: AbstractKinetics
    k0::Float64; k0_ea::Float64
    k2::Float64; k2_ea::Float64
    k3::Float64; k3_ea::Float64
end

"""
    WrfPhotolysis(channels, cap, A)

WRF host photolysis: metadata (name => scale pairs; cap = NaN when uncapped) with ONE
materialized s⁻¹ A-parameter (generic paramspec protocol) that the box driver updates.
Default A = 0 — no J data lives in the KPP tree; J values are scenario inputs.
"""
struct WrfPhotolysis <: AbstractKinetics
    channels::Vector{Pair{String,Float64}}
    cap::Float64
    A::Float64
end

"Sigmoid branching (MCM/WRF Elrod pairs): k = A·e^(B/T)·σ, σ = 1/(1 + C·e^(D/T)); complement selects (1−σ)."
struct SigmoidBranching <: AbstractKinetics
    A::Float64
    B::Float64
    C::Float64
    D::Float64
    is_complement::Bool
end

"""
    TunnelingArrhenius(A, b, Ea, C)

MCM 1,5-H-shift unimolecular rates (e.g. CISOPAO2 => C5HPALD1 + HO2):
k = A·T^b·exp(−Ea/T)·exp(C/T³) — the trailing factor is the MCM quantum-tunneling
correction `EXP(1.0E8/TEMP**3)`; Ea in K, C in K³, A in CGS s⁻¹ (order-1, X⁰ fold).
"""
struct TunnelingArrhenius <: AbstractKinetics
    A::Float64
    b::Float64
    Ea::Float64
    C::Float64
end

"Keff-family branch weight w = [nume]/([nume]+[den]+ε). ε = 1.0e-38 mol/m³ is a conditioning
floor ~6e14× stronger than the file's 1e-35 molec/cm³ (= 1.66e-53 mol/m³) — numerically
negligible for any real [nume]/[den]; the value is kept unchanged. ε is materialized as a
unit-bearing parameter (species symbols carry unit METADATA, so a bare Quantity cannot be
added to them)."
function _wrf_branch_weight(ctx, kin_nume::SpeciesID, kin_den::SpeciesID)
    eps = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_eps"), 1.0e-38, ChemMechSim.ChemUnits.conc)
    return ctx.cvar[kin_nume] / (ctx.cvar[kin_nume] + ctx.cvar[kin_den] + eps)
end

# —— needs_T —————————————————————————————————————————————————————————————————————

ChemMechSim.needs_T(::Union{WrfKeff2,WrfVbsYield,WrfPhotolysis}) = false
ChemMechSim.needs_T(::Union{WrfTroeFc,WrfChemAct,WrfDransfield,WrfEP2,WrfEP3,WrfPeroxy,WrfKeff,
                            WrfUsr9H2O,WrfHo2Ho2H2O,WrfK46,SigmoidBranching,
                            TunnelingArrhenius}) = true

# —— numeric evaluation (validation / RCONST grids; canonical m-mol-s units) ——————

_wrf_ep2_terms(k::WrfEP2, T::Real) =
    (k.a0 * exp(-k.c0 / T), k.a2 * exp(-k.c2 / T), k.a3 * exp(-k.c3 / T))
_wrf_ep3_terms(k::WrfEP3, T::Real) =
    (k.a1 * (T / 300.0)^k.b1 * exp(-k.c1 / T), k.a2 * (T / 300.0)^k.b2 * exp(-k.c2 / T))

"Numeric k(T) for T-only laws [canonical SI]."
wrf_k(k::WrfK46, T::Real) = begin
    k0 = k.k0 * exp(-k.k0_ea / T); k2 = k.k2 * exp(-k.k2_ea / T); k3 = k.k3 * exp(-k.k3_ea / T)
    k0 + k2 * k3 / (k2 + k3)
end

"Numeric k(T, M) for air-density laws."
wrf_k(k::WrfTroeFc, T::Real, M::Real) = begin
    k0 = k.low(T) * M; kinf = k.high(T); Pr = max(k0 / kinf, _WRF_PR_FLOOR)
    kinf * (Pr / (1 + Pr)) * k.Fc^(1 / (1 + (log10(Pr) / k.N)^2))
end
wrf_k(k::WrfChemAct, T::Real, M::Real) = begin
    k0 = k.low(T) * M; kinf = k.high(T); Pr = max(k0 / kinf, _WRF_PR_FLOOR)
    troe = kinf * (Pr / (1 + Pr)) * k.Fc^(1 / (1 + (log10(Pr) / k.N)^2))
    kact = k.act(T); kinf_a = k.act_kinf(T)
    Pra = max(kact * M / kinf_a, _WRF_PR_FLOOR)
    cact = kact / (1 + Pra) * k.Fc^(1 / (1 + (log10(Pra) / k.N)^2))
    troe + cact
end
wrf_k(k::WrfDransfield, T::Real, M::Real) = begin
    k0t = k.k0 * (T / 300.0)^k.k0b
    bcrit = max(k.beta * M * k0t / k.kinf, _WRF_PR_FLOOR)
    Trat = T / k.Tc
    d = 0.1 - 0.2605766891419492 * Trat
    dN = (1 - bcrit >= 0 ? 1 : -1) * abs(d)
    N = 0.75 + 0.5515539920171264 * Trat
    Bx = (log10(bcrit) - 0.12) / (N + dN)
    F = exp(-Trat / (1 + Bx * Bx))
    k0t * (k.beta * M / (1 + bcrit)) * F
end
wrf_k(k::WrfEP2, T::Real, M::Real) = begin
    k0t, k2t, k3t = _wrf_ep2_terms(k, T); km = k3t * M
    k0t + km / (1 + km / k2t)
end

"Numeric k(T, x) for EP3 with an explicit bath concentration x (total M or a species)."
wrf_k(k::WrfEP3, T::Real, x::Real) = begin
    k1t, k2t = _wrf_ep3_terms(k, T)
    k1t + k2t * x
end

"""
    wrf_k(kin, T; M, c) — numeric k for species-referencing laws. Returns the effective
rate CONSTANT (the row factor for peroxy), so callers multiply by the reactant mass
action themselves. `c` maps SpeciesID → concentration [mol/m³].
"""
wrf_k(k::WrfPeroxy, T::Real; c::AbstractDict) = begin
    K = k.row
    total = 0.0
    for (J, sid) in enumerate(k.species)
        aK, bK = k.adiag[K], k.bdiag[K]
        aJ, bJ = k.adiag[J], k.bdiag[J]
        overridden = !isnothing(k.a13) && ((K == 1 && J == 3) || (K == 3 && J == 1))
        aij = overridden ? k.a13 : (K == J ? aK : 2.0 * sqrt(aK * aJ))
        bij = overridden ? k.b13 : (K == J ? bK : 0.5 * (bK + bJ))
        # Fortran: RK_PEROX = ARR3(A, -B, T) = A*exp(+B/T) — negative activation.
        total += aij * exp(bij / T) * c[sid]
    end
    total
end
wrf_k(k::WrfKeff, T::Real; c::AbstractDict) = begin
    w = c[k.nume] / (c[k.nume] + c[k.den] + 1.0e-38)
    k.A0 * exp(-k.B0 / T) * (T / 300.0)^k.C0 * (k.y1 * w + k.y2 * (1 - w))
end
wrf_k(k::WrfKeff2, T::Real; c::AbstractDict) = begin
    w = c[k.nume] / (c[k.nume] + c[k.den] + 1.0e-38)
    k.C0 * (k.y1 * w + k.y2 * (1 - w))
end
wrf_k(k::WrfVbsYield, T::Real; c::AbstractDict) = begin
    w = c[k.nume] / (c[k.nume] + c[k.den] + 1.0e-38)
    k.prefactor * (k.alpha_hi * w + k.alpha_lo * (1 - w)) * k.mw_ratio
end
wrf_k(k::WrfUsr9H2O, T::Real; M::Real, c::AbstractDict) = begin
    ko = k.ko * exp(-k.ko_ea / T); kinf = k.kinf * exp(-k.kinf_ea / T) * M
    fc = 1 / c[k.h2o] + k.fc * exp(-k.fc_ea / T)
    (ko + kinf) * fc
end
wrf_k(k::WrfHo2Ho2H2O, T::Real; M::Real, c::AbstractDict) = begin
    rx1 = k.rx1 * exp(-k.rx1_ea / T)
    rx2 = k.rx2 * exp(-k.rx2_ea / T) * M
    rx3 = k.rx3 * exp(-k.rx3_ea / T) * c[k.h2o]
    (rx1 + rx2) * (1 + rx3)
end
wrf_k(k::SigmoidBranching, T::Real) = begin
    σ = 1 / (1 + k.C * exp(k.D / T))
    k.is_complement ? k.A * exp(k.B / T) * (1 - σ) : k.A * exp(k.B / T) * σ
end
wrf_k(k::TunnelingArrhenius, T::Real) = k.A * T^k.b * exp(-k.Ea / T) * exp(k.C / T^3)

# —— symbolic lowering (extensions of ChemMechSim.symbolic_rate) ——————————————————

function ChemMechSim.symbolic_rate(kin::WrfTroeFc, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfTroeFc): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    k0   = _wrf_limit_sym(ctx, "_low", kin.low, ctx.order + 1, Tref)
    kinf = _wrf_limit_sym(ctx, "_high", kin.high, ctx.order, Tref)
    M    = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    Pr   = max(k0 * M / kinf, _WRF_PR_FLOOR)
    F    = kin.Fc^(1 / (1 + (log10(Pr) / kin.N)^2))
    return kinf * (Pr / (1 + Pr)) * F * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfChemAct, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfChemAct): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    k0   = _wrf_limit_sym(ctx, "_low", kin.low, ctx.order + 1, Tref)
    kinf = _wrf_limit_sym(ctx, "_high", kin.high, ctx.order, Tref)
    M    = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    Pr   = max(k0 * M / kinf, _WRF_PR_FLOOR)
    troe = kinf * (Pr / (1 + Pr)) * kin.Fc^(1 / (1 + (log10(Pr) / kin.N)^2))
    kact = _wrf_limit_sym(ctx, "_act", kin.act, ctx.order, Tref)
    kina = _wrf_limit_sym(ctx, "_actkin", kin.act_kinf, 1, Tref)
    Pra  = max(kact * M / kina, _WRF_PR_FLOOR)
    cact = kact / (1 + Pra) * kin.Fc^(1 / (1 + (log10(Pra) / kin.N)^2))
    return (troe + cact) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfDransfield, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfDransfield): T-dependent but no T parameter.")
    Tref  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    A     = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k0A"), kin.k0, ChemMechSim._k_unit(ctx.order + 1, 0.0))
    θk0   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k0Ea"), 0.0, u"K")
    k0t   = A * (ctx.T / Tref)^kin.k0b * exp(-θk0 / ctx.T)
    Akinf = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_kinfA"), kin.kinf, ChemMechSim._k_unit(ctx.order, 0.0))
    kinf  = Akinf * exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_kinfEa"), 0.0, u"K") / ctx.T)
    M     = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    bcrit = max(kin.beta * M * k0t / kinf, _WRF_PR_FLOOR)
    Tc    = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tc"), kin.Tc, u"K")
    Trat  = ctx.T / Tc
    d     = 0.1 - 0.2605766891419492 * Trat
    dN    = ifelse(bcrit <= 1, abs(d), -abs(d))
    N     = 0.75 + 0.5515539920171264 * Trat
    Bx    = (log10(bcrit) - 0.12) / (N + dN)
    F     = exp(-Trat / (1 + Bx * Bx))
    return k0t * (kin.beta * M / (1 + bcrit)) * F * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfEP2, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfEP2): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    a0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a0A"), kin.a0, ChemMechSim._k_unit(ctx.order, 0.0))
    k0t = a0 * exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a0Ea"), kin.c0, u"K") / ctx.T)
    a2 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a2A"), kin.a2, ChemMechSim._k_unit(ctx.order, 0.0))
    k2t = a2 * exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a2Ea"), kin.c2, u"K") / ctx.T)
    a3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a3A"), kin.a3, ChemMechSim._k_unit(ctx.order + 1, 0.0))
    k3t = a3 * exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a3Ea"), kin.c3, u"K") / ctx.T)
    M = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    km = k3t * M
    return (k0t + km / (1 + km / k2t)) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfEP3, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfEP3): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    a1 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a1A"), kin.a1, ChemMechSim._k_unit(ctx.order, 0.0))
    k1t = a1 * (ctx.T / Tref)^kin.b1 *
          exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a1Ea"), kin.c1, u"K") / ctx.T)
    a2 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a2A"), kin.a2, ChemMechSim._k_unit(ctx.order + 1, 0.0))
    k2t = a2 * (ctx.T / Tref)^kin.b2 *
          exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a2Ea"), kin.c2, u"K") / ctx.T)
    x = kin.bath === nothing ? ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}()) : ctx.cvar[kin.bath]
    return (k1t + k2t * x) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfPeroxy, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfPeroxy): T-dependent but no T parameter.")
    K = kin.row
    factor = 0.0
    for (J, sid) in enumerate(kin.species)
        aK, bK = kin.adiag[K], kin.bdiag[K]
        aJ, bJ = kin.adiag[J], kin.bdiag[J]
        overridden = !isnothing(kin.a13) && ((K == 1 && J == 3) || (K == 3 && J == 1))
        aij = overridden ? kin.a13 : (K == J ? aK : 2.0 * sqrt(aK * aJ))
        bij = overridden ? kin.b13 : (K == J ? bK : 0.5 * (bK + bJ))
        a = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_px", J, "_A"), aij, ChemMechSim._k_unit(2, 0.0))
        # θ = −B: k = A·exp(−θ/T) = A·exp(+B/T), the Fortran negative-activation form.
        θ = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_px", J, "_theta"), -bij, u"K")
        factor = factor + a * exp(-θ / ctx.T) * ctx.cvar[sid]
    end
    return factor * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfKeff, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfKeff): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    A  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.A0, ChemMechSim._k_unit(ctx.order, 0.0))
    θ  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta"), kin.B0, u"K")
    w  = _wrf_branch_weight(ctx, kin.nume, kin.den)
    kf = A * exp(-θ / ctx.T) * (ctx.T / Tref)^kin.C0 * (kin.y1 * w + kin.y2 * (1 - w))
    return kf * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfKeff2, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    w = _wrf_branch_weight(ctx, kin.nume, kin.den)
    C0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.C0, ChemMechSim._k_unit(ctx.order, 0.0))
    return C0 * (kin.y1 * w + kin.y2 * (1 - w)) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfVbsYield, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    pref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.prefactor, ChemMechSim._k_unit(ctx.order, 0.0))
    w = _wrf_branch_weight(ctx, kin.nume, kin.den)
    yield = (kin.alpha_hi * w + kin.alpha_lo * (1 - w)) * kin.mw_ratio
    return pref * yield * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfUsr9H2O, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfUsr9H2O): T-dependent but no T parameter.")
    ko = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_koA"), kin.ko, ChemMechSim._k_unit(2, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_koEa"), kin.ko_ea, u"K") / ctx.T)
    kinf = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_kiA"), kin.kinf, ChemMechSim._k_unit(3, 0.0)) *
           exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_kiEa"), kin.kinf_ea, u"K") / ctx.T) *
           ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    fcA = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_fcA"), kin.fc, 1 / ChemMechSim.ChemUnits.conc) *
          exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_fcEa"), kin.fc_ea, u"K") / ctx.T)
    # fc adds to 1/[H2O]: conc⁻¹, not a rate constant.
    fc = 1 / ctx.cvar[kin.h2o] + fcA
    return (ko + kinf) * fc * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfHo2Ho2H2O, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfHo2Ho2H2O): T-dependent but no T parameter.")
    rx1 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_r1A"), kin.rx1, ChemMechSim._k_unit(2, 0.0)) *
          exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_r1Ea"), kin.rx1_ea, u"K") / ctx.T)
    rx2 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_r2A"), kin.rx2, ChemMechSim._k_unit(3, 0.0)) *
          exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_r2Ea"), kin.rx2_ea, u"K") / ctx.T) *
          ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    rx3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_r3A"), kin.rx3, 1 / ChemMechSim.ChemUnits.conc) *
          exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_r3Ea"), kin.rx3_ea, u"K") / ctx.T) *
          ctx.cvar[kin.h2o]
    # rx3·[H2O] is DIMENSIONLESS (the enhancement factor 1 + rx3).
    return (rx1 + rx2) * (1 + rx3) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WrfK46, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WrfK46): T-dependent but no T parameter.")
    k0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k0A"), kin.k0, ChemMechSim._k_unit(ctx.order, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k0Ea"), kin.k0_ea, u"K") / ctx.T)
    k2 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k2A"), kin.k2, ChemMechSim._k_unit(ctx.order, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k2Ea"), kin.k2_ea, u"K") / ctx.T)
    k3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k3A"), kin.k3, ChemMechSim._k_unit(ctx.order, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k3Ea"), kin.k3_ea, u"K") / ctx.T)
    return (k0 + k2 * k3 / (k2 + k3)) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

# WrfPhotolysis + SigmoidBranching ride the generic paramspec protocol.
ChemMechSim.paramspec(kin::WrfPhotolysis) = (afactor(:A, "", 0.0),)
ChemMechSim.body(kin::WrfPhotolysis) = (A, T) -> A
ChemMechSim.paramspec(kin::SigmoidBranching) =
    (afactor(:A, "", 0.0), kvalue(:B, "B"), plain(:C), kvalue(:D, "D"), plain(:is_complement))
ChemMechSim.body(kin::SigmoidBranching) = _sigmoid_body
_sigmoid_body(A, B, C, D, comp, T) = begin
    σ = 1 / (1 + C * exp(D / T))
    comp ? A * exp(B / T) * (1 - σ) : A * exp(B / T) * σ
end

# TunnelingArrhenius rides the generic paramspec protocol: b/Ea/C stay PLAIN
# (no K³ role exists for C, and the box driver lowers with checks=false like
# every large atmospheric mechanism).
ChemMechSim.paramspec(kin::TunnelingArrhenius) =
    (afactor(:A, "", 0.0), plain(:b), plain(:Ea), plain(:C))
ChemMechSim.body(kin::TunnelingArrhenius) = _tunneling_body
_tunneling_body(A, b, Ea, C, T) = A * T^b * exp(-Ea / T) * exp(C / T^3)

# —— one same-signature override: species-name regex gains `_` ———————————————————
# WRF species like O1D_CB4. Julia replaces ChemMechSim's method with a warning; late
# binding makes the module's internal call sites use the widened class.

@warn "WrfRates: replacing ChemMechSim._parse_terms (species-name regex gains `_` for WRF names like O1D_CB4)"

function ChemMechSim._parse_terms(s::AbstractString)
    result = Dict{String,Float64}()
    s = replace(s, r"\s-\s" => " + -")
    for term in split(s, "+")
        term = strip(term)
        isempty(term) && continue
        m = match(r"^(-)?\s*((?:\d+\.?\d*|\.\d+))?\s*([A-Za-z][A-Za-z0-9_()\-*,#]*)$", term)
        m === nothing && error("_parse_terms: cannot parse term \"$term\"")
        mag  = isnothing(m.captures[2]) ? 1.0 : parse(Float64, m.captures[2])
        coef = isnothing(m.captures[1]) ? mag : -mag
        name = m.captures[3]
        result[name] = get(result, name, 0.0) + coef
    end
    return result
end

# —— YAML handlers ——————————————————————————————————————————————————————————————

_unitctx(rxn, key, default) = haskey(rxn, key) ? Float64(rxn[key]) : default

_species_id(rxn, key, name_to_id) = begin
    name = String(rxn[key])
    haskey(name_to_id, name) ||
        error("wrf_rates: reaction \"$(rxn["equation"])\" references unknown species \"$name\"")
    name_to_id[name]
end

# default-efficiency-aware efficiencies parser (mirrors the Cantera extensible-rate
# convention emitted by the converter's catalytic-species three-body workaround).
function _wrf_parse_efficiencies(eff_dict::Union{Dict,Nothing}, default_α::Float64,
                                 name_to_id::Dict{String,SpeciesID})
    out = Dict{SpeciesID,Float64}()
    eff_dict === nothing && default_α == 1.0 && return out
    if eff_dict !== nothing
        for (name, α) in eff_dict
            haskey(name_to_id, String(name)) ||
                error("wrf_rates: efficiency references unknown species \"$name\"")
            out[name_to_id[String(name)]] = Float64(α)
        end
    end
    default_α == 1.0 && return out
    for (name, id) in name_to_id
        haskey(out, id) || (out[id] = default_α)
    end
    return out
end

function _wrf_arrhenius_from_rc(rc, ctx, order::Real)
    A  = ChemMechSim.convert_afactor(Float64(rc["A"]), ctx, order)
    b  = Float64(rc["b"])
    Ea = Float64(rc["Ea"]) * ctx.ea_J_per_mol
    ChemMechSim.ElementaryArrhenius(A, b, Ea)
end

function _wrf_three_body_parser(rxn_dict, reactants, name_to_id, ctx)
    order = sum(values(reactants)) + 1
    base = _wrf_arrhenius_from_rc(rxn_dict["rate-constant"], ctx, order)
    default_α = Float64(get(rxn_dict, "default-efficiency", 1.0))
    eff = _wrf_parse_efficiencies(get(rxn_dict, "efficiencies", nothing), default_α, name_to_id)
    ChemMechSim.ThirdBodyArrhenius(base, eff)
end

function _wrf_falloff_parser(rxn_dict, reactants, name_to_id, ctx)
    base_order = sum(values(reactants))
    high_rate = _wrf_arrhenius_from_rc(rxn_dict["high-P-rate-constant"], ctx, base_order)
    low_rate  = _wrf_arrhenius_from_rc(rxn_dict["low-P-rate-constant"], ctx, base_order + 1)
    default_α = Float64(get(rxn_dict, "default-efficiency", 1.0))
    eff = _wrf_parse_efficiencies(get(rxn_dict, "efficiencies", nothing), default_α, name_to_id)
    if haskey(rxn_dict, "Troe")
        t = rxn_dict["Troe"]
        T2 = Float64(get(t, "T2", 1e30))
        tp = ChemMechSim.TroeParams(Float64(t["A"]), Float64(t["T1"]), T2, Float64(t["T3"]))
        ChemMechSim.TroeFalloff(low_rate, high_rate, eff, tp)
    else
        ChemMechSim.LindemannFalloff(low_rate, high_rate, eff)
    end
end

"""
    wrf_rate_handlers() -> Dict{String,Function}

Handlers for the converter's WRF reaction types, for
`load_mechanism(path; rate_type_handlers=wrf_rate_handlers())`. Also overrides the
built-in `three-body` / `falloff` parsers with default-efficiency-aware versions.
YAML `units:` conversions are applied here — file units are CGS molec/cm³/s with Ea
in K (KPP R=1 convention, kept in Kelvin).
"""
function wrf_rate_handlers()
    D = Dict{String,Function}()

    D["wrf-troe-fc"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        low = WrfArrLimit(convert_afactor(Float64(rxn["low-A"]), ctx, ord + 1),
                          Float64(rxn["low-b"]), Float64(rxn["low-Ea"]))
        high = WrfArrLimit(convert_afactor(Float64(rxn["high-A"]), ctx, ord),
                           Float64(rxn["high-b"]), Float64(rxn["high-Ea"]))
        WrfTroeFc(low, high, Float64(rxn["Fc"]), _unitctx(rxn, "N", 1.0))
    end

    # racm_soa_vbs k57 / racm_soa_vbs_het k63 (CO+OH): pure (300/T)^n limits, no
    # Ea anywhere in the Fortran bodies — Ea hardwired to 0. n0/ninf/nact/ninf_act
    # are (300/T) exponents, hence the leading minus into the (T/300)^b WrfArrLimit.
    D["wrf-chem-act"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        low = WrfArrLimit(convert_afactor(Float64(rxn["k0"]), ctx, ord + 1),
                          -Float64(rxn["n0"]), 0.0)
        high = WrfArrLimit(convert_afactor(Float64(rxn["kinf"]), ctx, ord),
                           -Float64(rxn["ninf"]), 0.0)
        act = WrfArrLimit(convert_afactor(Float64(rxn["kact"]), ctx, ord),
                          -Float64(rxn["nact"]), 0.0)
        actkinf = WrfArrLimit(convert_afactor(Float64(rxn["kinf_act"]), ctx, 1),
                              -Float64(get(rxn, "ninf_act", 0.0)), 0.0)
        WrfChemAct(low, high, Float64(rxn["Fc"]), act, actkinf, _unitctx(rxn, "N", 1.0))
    end

    D["wrf-dransfield"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WrfDransfield(Float64(rxn["beta"]),
                      convert_afactor(Float64(rxn["k0"]), ctx, ord + 1),
                      Float64(get(rxn, "k0-b", 0.0)),
                      convert_afactor(Float64(rxn["kinf"]), ctx, ord),
                      Float64(rxn["Tc"]))
    end

    D["wrf-ep2"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WrfEP2(convert_afactor(Float64(rxn["a0"]), ctx, ord), Float64(rxn["c0"]),
               convert_afactor(Float64(rxn["a2"]), ctx, ord), Float64(rxn["c2"]),
               convert_afactor(Float64(rxn["a3"]), ctx, ord + 1), Float64(rxn["c3"]))
    end

    D["wrf-ep3"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        bath = get(rxn, "bath", nothing) === nothing || rxn["bath"] == "" ?
               nothing : _species_id(rxn, "bath", name_to_id)
        WrfEP3(convert_afactor(Float64(rxn["a1"]), ctx, ord), _unitctx(rxn, "b1", 0.0),
               Float64(rxn["c1"]),
               convert_afactor(Float64(rxn["a2"]), ctx, ord + 1), _unitctx(rxn, "b2", 0.0),
               Float64(rxn["c2"]), bath)
    end

    D["wrf-peroxy"] = function (rxn, reactants, name_to_id, ctx)
        # Guard (F3): the a-diag is converted at order 2 UNCONDITIONALLY. The cbmz
        # peroxy rows are unimolecular ("XO2 => ...") — the 2nd concentration enters
        # through Σ_J a_KJ·[X_J] at eval time, so the load-time unit invariant holds.
        # A bimolecular peroxy row would be off by exactly X^±1 — reject it loudly.
        sum(values(reactants)) == 1 ||
            error("wrf_rates: wrf-peroxy \"$(rxn["equation"])\" must be unimolecular ",
                  "(order-2 a-diag is hardcoded); got reactant order ",
                  sum(values(reactants)))
        species = SpeciesID[_species_id(rxn, "x$j", name_to_id) for j in 1:10]
        adiag = convert_afactor.(Float64.(rxn["a-diag"]), Ref(ctx), Ref(2))
        bdiag = Float64.(rxn["b-diag"])
        a13 = haskey(rxn, "a13") ? convert_afactor(Float64(rxn["a13"]), ctx, 2) : nothing
        b13 = haskey(rxn, "b13") ? Float64(rxn["b13"]) : nothing
        WrfPeroxy(Int(rxn["row"]), species, adiag, bdiag, a13, b13)
    end

    D["wrf-keff"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WrfKeff(convert_afactor(Float64(rxn["A0"]), ctx, ord), Float64(rxn["B0"]),
                Float64(rxn["C0"]), Float64(rxn["y1"]), Float64(rxn["y2"]),
                _species_id(rxn, "nume", name_to_id), _species_id(rxn, "den", name_to_id))
    end

    D["wrf-keff2"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WrfKeff2(convert_afactor(Float64(rxn["C0"]), ctx, ord), Float64(rxn["y1"]),
                 Float64(rxn["y2"]), _species_id(rxn, "nume", name_to_id),
                 _species_id(rxn, "den", name_to_id))
    end

    D["wrf-vbs-yield"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        pf = Float64(rxn["prefactor"])
        # A bare vbs_yield callsite (coefficient exactly 1.0) is a pure
        # DIMENSIONLESS channel weight: converting it as an order-2 rate
        # constant inflates it by X = 6.022e17 and gated the mozart_aq
        # titration basin. Dimensional multipliers (5.4e-11 etc.) keep the
        # order-2 fold. (WrfVbsYield's own mass action supplies the reactant
        # concentrations; the yield itself is dimensionless.)
        WrfVbsYield(convert_afactor(pf, ctx, pf == 1.0 ? 1 : ord),
                    Float64(rxn["alpha-hi"]), Float64(rxn["alpha-lo"]),
                    Float64(rxn["mw-ratio"]), _species_id(rxn, "nume", name_to_id),
                    _species_id(rxn, "den", name_to_id))
    end

    D["wrf-usr9"] = function (rxn, reactants, name_to_id, ctx)
        WrfUsr9H2O(convert_afactor(Float64(rxn["ko"]), ctx, 2), Float64(rxn["ko-ea"]),
                   convert_afactor(Float64(rxn["kinf"]), ctx, 3), Float64(rxn["kinf-ea"]),
                   convert_afactor(Float64(rxn["fc"]), ctx, 2), Float64(rxn["fc-ea"]),
                   _species_id(rxn, "h2o", name_to_id))
    end

    D["wrf-ho2ho2-h2o"] = function (rxn, reactants, name_to_id, ctx)
        WrfHo2Ho2H2O(convert_afactor(Float64(rxn["rx1"]), ctx, 2), Float64(rxn["rx1-ea"]),
                     convert_afactor(Float64(rxn["rx2"]), ctx, 3), Float64(rxn["rx2-ea"]),
                     convert_afactor(Float64(rxn["rx3"]), ctx, 2), Float64(rxn["rx3-ea"]),
                     _species_id(rxn, "h2o", name_to_id))
    end

    D["wrf-k46"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        WrfK46(convert_afactor(Float64(rxn["k0"]), ctx, ord), Float64(rxn["k0-ea"]),
               convert_afactor(Float64(rxn["k2"]), ctx, ord), Float64(rxn["k2-ea"]),
               convert_afactor(Float64(rxn["k3"]), ctx, ord), Float64(rxn["k3-ea"]))
    end

    D["wrf-photolysis"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        ord == 1 || error("wrf_rates: photolysis \"$(rxn["equation"])\" has order $ord (expected 1)")
        channels = Pair{String,Float64}[]
        for ch in rxn["channels"]
            push!(channels, String(ch["name"]) => Float64(ch["scale"]))
        end
        cap = haskey(rxn, "cap") ? Float64(rxn["cap"]) : NaN
        WrfPhotolysis(channels, cap, 0.0)
    end

    D["sigmoid-branching"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        SigmoidBranching(convert_afactor(Float64(rxn["A"]), ctx, ord),
                         Float64(rxn["B"]), Float64(rxn["C"]), Float64(rxn["D"]),
                         Bool(get(rxn, "is_complement", false)))
    end

    D["tunneling-arrhenius"] = function (rxn, reactants, name_to_id, ctx)
        ord = sum(values(reactants))
        TunnelingArrhenius(convert_afactor(Float64(rxn["A"]), ctx, ord),
                           Float64(rxn["b"]), Float64(rxn["Ea"]), Float64(rxn["C"]))
    end

    # Built-in parser overrides: default-efficiency support (catalytic three-body).
    D["three-body"] = _wrf_three_body_parser
    D["falloff"] = _wrf_falloff_parser

    return D
end

end # module WrfRates
