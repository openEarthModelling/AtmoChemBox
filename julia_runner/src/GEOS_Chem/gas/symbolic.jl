# —— symbolic lowering (extensions of ChemMechSim.symbolic_rate) ————————————

function ChemMechSim.symbolic_rate(kin::GcTroeBranch, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcTroeBranch): T-dependent but no T parameter.")
    M = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    if kin.mode == "plain"
        lowU  = _gc_limit_sym(ctx, "_low",  kin.low,  ctx.order + 1)
        highU = _gc_limit_sym(ctx, "_high", kin.high, ctx.order)
        Pr = max(lowU * M / highU, _GC_PR_FLOOR)
        k  = _gc_troe1(highU, Pr, kin.Fc, kin.N)
    else
        ctx.order == 2 || error("symbolic_rate(GcTroeBranch branch): the s⁻¹-family ",
                                "K/D core is pinned to reactant order 2; got ", ctx.order)
        lowU  = _gc_limit_sym(ctx, "_low",  kin.low,  ctx.order)        # ×[M] → s⁻¹
        highU = _gc_limit_sym(ctx, "_high", kin.high, ctx.order - 1)   # s⁻¹ family
        Pr = max(lowU * M / highU, _GC_PR_FLOOR)
        K  = _gc_troe1(highU, Pr, kin.Fc, kin.N)
        A   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_arr_A"), kin.arr_A,
                                     ChemMechSim._k_unit(ctx.order, 0.0))
        θ   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_arr_theta"), -kin.arr_c, u"K")
        y0  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_arr_y0"), kin.arr_y0, u"K^-1")
        karr = A * (kin.arr_x0 - ctx.T * y0) * exp(-θ / ctx.T)
        S = kin.branch == "K" ? K : kin.D
        k = karr * S / (K + kin.D)
        kin.clamp_max0 && (k = max(k, 0.0))
    end
    return kin.scale * k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcJpl, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcJpl): T-dependent but no T parameter.")
    # Association-channel core at fixed physical orders 3/2 (per-class doc).
    lowU  = _gc_limit_sym(ctx, "_low",  kin.low,  3)
    highU = _gc_limit_sym(ctx, "_high", kin.high, 2)
    M  = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    Pr = max(lowU * M / highU, _GC_PR_FLOOR)
    assoc = _gc_troe1(highU, Pr, kin.Fc, kin.N)
    if kin.mode == "eq"
        ctx.order == 1 || error("symbolic_rate(GcJpl eq): decomposition rows are order 1; got ",
                                ctx.order)
        backA = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_back_A"), kin.back_A,
                                       1 / ChemMechSim.ChemUnits.conc)   # K_eq family: conc⁻¹
        θb    = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_back_theta"), -kin.back_c, u"K")
        k = assoc / (backA * exp(-θb / ctx.T))
    else
        ctx.order == 2 || error("symbolic_rate(GcJpl ac): activation rows are order 2; got ",
                                ctx.order)
        actA = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_act_A"), kin.act_A,
                                      ChemMechSim._k_unit(2, 0.0))
        θa   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_act_theta"), -kin.act_c, u"K")
        k = actA * exp(-θa / ctx.T) * (1 - assoc / highU)
    end
    return kin.scale * k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

# gc-rational-M slot roles: per-family dimensional table (struct docstring).
const _GC_RAT_ROLES = Dict{String,NTuple{4,Symbol}}(
    "GC_EPO_a"      => (:rate2,  :rate3, :plain, :conc_inv),
    "GC_GLYXNO3_ac" => (:rate1,  :rate2, :conc,  :plain),
    "GC_DMSOH_acac" => (:rate3,  :rate3, :plain, :plain),
)

"Param unit for a gc-rational-M slot role."
_gc_role_unit(::Val{:rate1})    = ChemMechSim._k_unit(1, 0.0)
_gc_role_unit(::Val{:rate2})    = ChemMechSim._k_unit(2, 0.0)
_gc_role_unit(::Val{:rate3})    = ChemMechSim._k_unit(3, 0.0)
_gc_role_unit(::Val{:conc})     = ChemMechSim.ChemUnits.conc
_gc_role_unit(::Val{:conc_inv}) = 1 / ChemMechSim.ChemUnits.conc

"Load-time CGS→SI value conversion for a slot role (struct docstring table)."
_gc_role_convert(v::Float64, ctx, ::Val{:rate1})    = convert_afactor(v, ctx, 1)
_gc_role_convert(v::Float64, ctx, ::Val{:rate2})    = convert_afactor(v, ctx, 2)
_gc_role_convert(v::Float64, ctx, ::Val{:rate3})    = convert_afactor(v, ctx, 3)
# order-0 factor is exactly molec/cm³ → mol/m³ (X⁻¹); order-2 factor is conc⁻¹ (X).
_gc_role_convert(v::Float64, ctx, ::Val{:conc})     = convert_afactor(v, ctx, 0)
_gc_role_convert(v::Float64, ctx, ::Val{:conc_inv}) = convert_afactor(v, ctx, 2)
_gc_role_convert(v::Float64, ctx, ::Val{:plain})    = v

"Symbolic Σ coeff_i·exp(exp_i/T) (+ nothing else); role picks param-vs-plain."
function _gc_slot_sum(ctx, tag::String, coeffs::Vector{Float64}, exps::Vector{Float64}, role::Symbol)
    length(coeffs) == length(exps) ||
        error("geos_rates: slot ", tag, " has ", length(coeffs), " coefficients but ",
              length(exps), " exponents")
    isempty(coeffs) && return 0.0
    s = 0.0
    for i in eachindex(coeffs)
        θ = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_", i, "_th"), -exps[i], u"K")
        term = exp(-θ / ctx.T)
        if role === :plain
            s += coeffs[i] * term
        else
            p = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_", i, "_A"), coeffs[i],
                                       _gc_role_unit(Val(role)))
            s += p * term
        end
    end
    return s
end

function ChemMechSim.symbolic_rate(kin::GcRationalM, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcRationalM): T-dependent but no T parameter.")
    ctx.order == 2 || error("symbolic_rate(GcRationalM): slot orders are family-pinned to ",
                            "reactant order 2; got ", ctx.order)
    roles = get(_GC_RAT_ROLES, kin.family, nothing)
    roles === nothing && error("symbolic_rate(GcRationalM): unknown family \"", kin.family,
                               "\" — add its slot table before use")
    M = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    num = _gc_slot_sum(ctx, "_n0", kin.num0, kin.num0c, roles[1]) +
          M * _gc_slot_sum(ctx, "_n1", kin.num1, kin.num1c, roles[2])
    den = _gc_slot_sum(ctx, "_d0", kin.den0, kin.den0d, roles[3]) +
          M * _gc_slot_sum(ctx, "_d1", kin.den1, kin.den1d, roles[4])
    return kin.scale * (num / den) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcArrMobius, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcArrMobius): T-dependent but no T parameter.")
    ctx.order == 2 || error("symbolic_rate(GcArrMobius): pinned to reactant order 2; got ",
                            ctx.order)
    A  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.A, ChemMechSim._k_unit(2, 0.0))
    θc = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta"), -kin.c, u"K")
    g  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Xgamma"), kin.X_gamma, u"K^-1")
    d  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Xdelta"), kin.X_delta, u"K")
    e3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Xeps"), kin.X_eps, u"K^3")
    X   = kin.X_A * exp(g * ctx.T + d / ctx.T + e3 / ctx.T^3)   # dimensionless, file units
    num = kin.u0 + kin.u1 * X
    kin.clamp_num == "max0" && (num = max(num, 0.0))
    kin.clamp_num == "min1" && (num = min(num, 1.0))
    return kin.scale * A * exp(-θc / ctx.T) * (num / (kin.v0 + kin.v1 * X)) *
           ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcHo2ho2, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcHo2ho2): T-dependent but no T parameter.")
    ctx.order == 2 || error("symbolic_rate(GcHo2ho2): pinned to reactant order 2; got ",
                            ctx.order)
    a0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a0_A"), kin.a0, ChemMechSim._k_unit(2, 0.0))
    θ0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a0_theta"), -kin.c0, u"K")
    a1 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a1_A"), kin.a1, ChemMechSim._k_unit(3, 0.0))
    θ1 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a1_theta"), -kin.c1, u"K")
    w  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_w_A"), kin.w_A,
                                1 / ChemMechSim.ChemUnits.conc)  # conc⁻¹: the 1.4e-21 water factor
    θw = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_w_theta"), -kin.w_c, u"K")
    M  = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    base = a0 * exp(-θ0 / ctx.T) + a1 * exp(-θ1 / ctx.T) * M
    return kin.scale * base * (1 + w * exp(-θw / ctx.T) * ctx.cvar[kin.h2o]) *
           ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcTunnelingPlus, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcTunnelingPlus): T-dependent but no T parameter.")
    ctx.order == 1 || error("symbolic_rate(GcTunnelingPlus): unimolecular rows are order 1; got ",
                            ctx.order)
    a0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.a0, ChemMechSim._k_unit(1, 0.0))
    θb = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta"), -kin.b0, u"K")
    θ3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta3"), -kin.c0, u"K^3")
    e0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_e0"), kin.e0, u"K^-1")
    kraw = a0 * (kin.d0 + ctx.T * e0) * exp(-θb / ctx.T) * exp(-θ3 / ctx.T^3)
    return kin.scale * max(kraw, 0.0) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

