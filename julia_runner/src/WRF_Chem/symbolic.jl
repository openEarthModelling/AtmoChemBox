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

ChemMechSim.needs_T(::Union{WRF_Chem_Keff2,WRF_Chem_VbsYield}) = false
ChemMechSim.needs_T(::Union{WRF_Chem_TroeFc,WRF_Chem_ChemAct,WRF_Chem_Dransfield,WRF_Chem_EP2,WRF_Chem_EP3,WRF_Chem_Peroxy,WRF_Chem_Keff,
                            WRF_Chem_Usr9H2O,WRF_Chem_Ho2Ho2H2O,WRF_Chem_K46,SigmoidBranching,
                            TunnelingArrhenius}) = true

# —— numeric evaluation (validation / RCONST grids; canonical m-mol-s units) ——————

_wrf_ep2_terms(k::WRF_Chem_EP2, T::Real) =
    (k.a0 * exp(-k.c0 / T), k.a2 * exp(-k.c2 / T), k.a3 * exp(-k.c3 / T))
_wrf_ep3_terms(k::WRF_Chem_EP3, T::Real) =
    (k.a1 * (T / 300.0)^k.b1 * exp(-k.c1 / T), k.a2 * (T / 300.0)^k.b2 * exp(-k.c2 / T))

"Numeric k(T) for T-only laws [canonical SI]."
wrf_chem_k(k::WRF_Chem_K46, T::Real) = begin
    k0 = k.k0 * exp(-k.k0_ea / T); k2 = k.k2 * exp(-k.k2_ea / T); k3 = k.k3 * exp(-k.k3_ea / T)
    k0 + k2 * k3 / (k2 + k3)
end

"Numeric k(T, M) for air-density laws."
wrf_chem_k(k::WRF_Chem_TroeFc, T::Real, M::Real) = begin
    k0 = k.low(T) * M; kinf = k.high(T); Pr = max(k0 / kinf, _WRF_PR_FLOOR)
    kinf * (Pr / (1 + Pr)) * k.Fc^(1 / (1 + (log10(Pr) / k.N)^2))
end
wrf_chem_k(k::WRF_Chem_ChemAct, T::Real, M::Real) = begin
    k0 = k.low(T) * M; kinf = k.high(T); Pr = max(k0 / kinf, _WRF_PR_FLOOR)
    troe = kinf * (Pr / (1 + Pr)) * k.Fc^(1 / (1 + (log10(Pr) / k.N)^2))
    kact = k.act(T); kinf_a = k.act_kinf(T)
    Pra = max(kact * M / kinf_a, _WRF_PR_FLOOR)
    cact = kact / (1 + Pra) * k.Fc^(1 / (1 + (log10(Pra) / k.N)^2))
    troe + cact
end
wrf_chem_k(k::WRF_Chem_Dransfield, T::Real, M::Real) = begin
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
wrf_chem_k(k::WRF_Chem_EP2, T::Real, M::Real) = begin
    k0t, k2t, k3t = _wrf_ep2_terms(k, T); km = k3t * M
    k0t + km / (1 + km / k2t)
end

"Numeric k(T, x) for EP3 with an explicit bath concentration x (total M or a species)."
wrf_chem_k(k::WRF_Chem_EP3, T::Real, x::Real) = begin
    k1t, k2t = _wrf_ep3_terms(k, T)
    k1t + k2t * x
end

"""
    wrf_chem_k(kin, T; M, c) — numeric k for species-referencing laws. Returns the effective
rate CONSTANT (the row factor for peroxy), so callers multiply by the reactant mass
action themselves. `c` maps SpeciesID → concentration [mol/m³].
"""
wrf_chem_k(k::WRF_Chem_Peroxy, T::Real; c::AbstractDict) = begin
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
wrf_chem_k(k::WRF_Chem_Keff, T::Real; c::AbstractDict) = begin
    w = c[k.nume] / (c[k.nume] + c[k.den] + 1.0e-38)
    k.A0 * exp(-k.B0 / T) * (T / 300.0)^k.C0 * (k.y1 * w + k.y2 * (1 - w))
end
wrf_chem_k(k::WRF_Chem_Keff2, T::Real; c::AbstractDict) = begin
    w = c[k.nume] / (c[k.nume] + c[k.den] + 1.0e-38)
    k.C0 * (k.y1 * w + k.y2 * (1 - w))
end
wrf_chem_k(k::WRF_Chem_VbsYield, T::Real; c::AbstractDict) = begin
    w = c[k.nume] / (c[k.nume] + c[k.den] + 1.0e-38)
    k.prefactor * (k.alpha_hi * w + k.alpha_lo * (1 - w)) * k.mw_ratio
end
wrf_chem_k(k::WRF_Chem_Usr9H2O, T::Real; M::Real, c::AbstractDict) = begin
    ko = k.ko * exp(-k.ko_ea / T); kinf = k.kinf * exp(-k.kinf_ea / T) * M
    fc = 1 / c[k.h2o] + k.fc * exp(-k.fc_ea / T)
    (ko + kinf) * fc
end
wrf_chem_k(k::WRF_Chem_Ho2Ho2H2O, T::Real; M::Real, c::AbstractDict) = begin
    rx1 = k.rx1 * exp(-k.rx1_ea / T)
    rx2 = k.rx2 * exp(-k.rx2_ea / T) * M
    rx3 = k.rx3 * exp(-k.rx3_ea / T) * c[k.h2o]
    (rx1 + rx2) * (1 + rx3)
end
wrf_chem_k(k::SigmoidBranching, T::Real) = begin
    σ = 1 / (1 + k.C * exp(k.D / T))
    k.is_complement ? k.A * exp(k.B / T) * (1 - σ) : k.A * exp(k.B / T) * σ
end
wrf_chem_k(k::TunnelingArrhenius, T::Real) = k.A * T^k.b * exp(-k.Ea / T) * exp(k.C / T^3)

# —— symbolic lowering (extensions of ChemMechSim.symbolic_rate) ——————————————————

function ChemMechSim.symbolic_rate(kin::WRF_Chem_TroeFc, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_TroeFc): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    k0   = _wrf_limit_sym(ctx, "_low", kin.low, ctx.order + 1, Tref)
    kinf = _wrf_limit_sym(ctx, "_high", kin.high, ctx.order, Tref)
    M    = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    Pr   = max(k0 * M / kinf, _WRF_PR_FLOOR)
    F    = kin.Fc^(1 / (1 + (log10(Pr) / kin.N)^2))
    return kinf * (Pr / (1 + Pr)) * F * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WRF_Chem_ChemAct, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_ChemAct): T-dependent but no T parameter.")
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

function ChemMechSim.symbolic_rate(kin::WRF_Chem_Dransfield, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_Dransfield): T-dependent but no T parameter.")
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

function ChemMechSim.symbolic_rate(kin::WRF_Chem_EP2, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_EP2): T-dependent but no T parameter.")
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

function ChemMechSim.symbolic_rate(kin::WRF_Chem_EP3, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_EP3): T-dependent but no T parameter.")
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

function ChemMechSim.symbolic_rate(kin::WRF_Chem_Peroxy, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_Peroxy): T-dependent but no T parameter.")
    K = kin.row
    factor = 0.0
    for (J, sid) in enumerate(kin.species)
        aK, bK = kin.adiag[K], kin.bdiag[K]
        aJ, bJ = kin.adiag[J], kin.bdiag[J]
        overridden = !isnothing(kin.a13) && ((K == 1 && J == 3) || (K == 3 && J == 1))
        aij = overridden ? kin.a13 : (K == J ? aK : 2.0 * sqrt(aK * aJ))
        bij = overridden ? kin.b13 : (K == J ? bK : 0.5 * (bK + bJ))
        # ctx.order is the row's DECLARED effective order (Σν+1 — the parse-side guard
        # enforces it), matching the order the A-factors were converted at; the unit
        # metadata here must track the same source instead of the old hardcode 2.
        a = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_px", J, "_A"), aij, ChemMechSim._k_unit(ctx.order, 0.0))
        # θ = −B: k = A·exp(−θ/T) = A·exp(+B/T), the Fortran negative-activation form.
        θ = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_px", J, "_theta"), -bij, u"K")
        factor = factor + a * exp(-θ / ctx.T) * ctx.cvar[sid]
    end
    return factor * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WRF_Chem_Keff, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_Keff): T-dependent but no T parameter.")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Tref"), 300.0, u"K")
    A  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.A0, ChemMechSim._k_unit(ctx.order, 0.0))
    θ  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta"), kin.B0, u"K")
    w  = _wrf_branch_weight(ctx, kin.nume, kin.den)
    kf = A * exp(-θ / ctx.T) * (ctx.T / Tref)^kin.C0 * (kin.y1 * w + kin.y2 * (1 - w))
    return kf * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WRF_Chem_Keff2, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    w = _wrf_branch_weight(ctx, kin.nume, kin.den)
    C0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.C0, ChemMechSim._k_unit(ctx.order, 0.0))
    return C0 * (kin.y1 * w + kin.y2 * (1 - w)) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WRF_Chem_VbsYield, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    pref = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.prefactor, ChemMechSim._k_unit(ctx.order, 0.0))
    w = _wrf_branch_weight(ctx, kin.nume, kin.den)
    yield = (kin.alpha_hi * w + kin.alpha_lo * (1 - w)) * kin.mw_ratio
    return pref * yield * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::WRF_Chem_Usr9H2O, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_Usr9H2O): T-dependent but no T parameter.")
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

function ChemMechSim.symbolic_rate(kin::WRF_Chem_Ho2Ho2H2O, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_Ho2Ho2H2O): T-dependent but no T parameter.")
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

function ChemMechSim.symbolic_rate(kin::WRF_Chem_K46, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(WRF_Chem_K46): T-dependent but no T parameter.")
    k0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k0A"), kin.k0, ChemMechSim._k_unit(ctx.order, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k0Ea"), kin.k0_ea, u"K") / ctx.T)
    k2 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k2A"), kin.k2, ChemMechSim._k_unit(ctx.order, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k2Ea"), kin.k2_ea, u"K") / ctx.T)
    k3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k3A"), kin.k3, ChemMechSim._k_unit(ctx.order, 0.0)) *
         exp(-ChemMechSim.rate_param(Symbol("k_", ctx.j, "_k3Ea"), kin.k3_ea, u"K") / ctx.T)
    return (k0 + k2 * k3 / (k2 + k3)) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

# SigmoidBranching rides the generic paramspec protocol (Photolysis's
# paramspec/body moved to the shared module src/Photolysis.jl, 2026-11-06).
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

