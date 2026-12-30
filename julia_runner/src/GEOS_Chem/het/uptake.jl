# ═════════════════════════════════════════════════════════════════════════════
# The kinetics law
# ═════════════════════════════════════════════════════════════════════════════

"""
    GEOS_Chem_HetUptake(function_name, mw_species, mw, gates, terms, second_order,
                  state_second_order, tail [, kii_limiting])

The `gc-het-uptake` AND `gc-het-halide-uptake` kinetics law (P2 reuses the
struct — the driver's het_type is unchanged; P4's 5 SO2uptkby* rows ride it
too): parsed het-params + the schema evaluator.  Lowers through its own
`ChemMechSim.symbolic_rate` extension (direction A step 2 — the six gc-*
gas-law seam in GEOS_Chem_Gas.jl): the rate-law expression lives IN the RHS over
named default-0 scenario parameters that the law's refresh layer
(`geos_chem_het_layer`) writes on a dt grid from a `HetScenario` + concentrations.
`second_order` is the PRESCRIBED educt's scenario-dict key (`nothing` on
order-1 rows; option B — the educt left the equation at freeze time, its
concentration comes from HetScenario.educt_conc).  `state_second_order`
(P2, halide gas-educt rows) names an educt that STAYS a state reactant
(H2O/HCl/HBr/SO2 — a real tracer, not a reservoir): row order 2, RHS =
k_{j}_K2·[gas]·[educt] with the kIIR1Ltd fold refreshed per tick from the
STATE educt concentration.  `tail` (:none or :HSO3m/:SO3mm) multiplies the
folded k by the scenario fraction AFTER kIIR1Ltd (the HOCl SO2 rows).
`kii_limiting` (P4, :mw_species default) selects the kIIR1Ltd argument order
on state-second-order rows: the halide rows call
`kiir1_ltd(c[mw_species], c[educt], k1)` (the uptaking gas LIMITS), while
the 14.8.0 SO2uptkby* rows invert it — the Fortran calls
`kIIR1Ltd(C(ind_EDUCT), C(ind_SO2), k)` (:1237/:1262/:1287/:1312): the OXIDANT
educt limits and SO2 (the mw_species) is the abundant side.
"""
struct GEOS_Chem_HetUptake <: AbstractKinetics
    function_name::String
    mw_species::String
    mw::Float64
    gates::Vector{String}
    terms::Vector{HetTerm}
    second_order::Union{String,Nothing}
    state_second_order::Union{String,Nothing}
    tail::Symbol
    kii_limiting::Symbol
end

GEOS_Chem_HetUptake(function_name, mw_species, mw, gates, terms, second_order) =
    GEOS_Chem_HetUptake(function_name, mw_species, mw, gates, terms, second_order,
                  nothing, :none, :mw_species)

GEOS_Chem_HetUptake(function_name, mw_species, mw, gates, terms, second_order,
              state_second_order, tail) =
    GEOS_Chem_HetUptake(function_name, mw_species, mw, gates, terms, second_order,
                  state_second_order, tail, :mw_species)

# The resistor reads √T → the box's T parameter must exist (ctx.T).
ChemMechSim.needs_T(::GEOS_Chem_HetUptake) = true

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
    ChemMechSim.symbolic_rate(kin::GEOS_Chem_HetUptake, rx, ctx) -> rate expression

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
  reactant; P4's SO2uptkby* order-2 rows ride the same branch): `k_{j}_K2 ·
  [k_{j}_tail] · mass_action(gas, educt)` — the kIIR1Ltd fold resolves per
  tick from the STATE educt concentration (argument order by
  `kin.kii_limiting`); the tail (HOCl SO2 rows) multiplies the fold's
  result, after kIIR1Ltd exactly as in the Fortran.

Every minted parameter defaults 0 → a layerless box is structurally
zero-perturbation.  Only the order-1 (uptake) path reads ctx.T — the inline
resistor keeps √T and dfkg(NUMDEN) in the RHS, so a box without a T
parameter cannot host those rows.  The two second-order paths resolve the
whole resistor per tick into k_K1/k_K2 (their RHS references no T at all —
a pure-halide fixture lowers T-less, pinned by the halide fixture testset);
the scenario's T must still equal the box temperature for the refresh.
"""
function ChemMechSim.symbolic_rate(kin::GEOS_Chem_HetUptake, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    want = kin.second_order !== nothing ? 1 :
           kin.state_second_order !== nothing ? 2 : 1
    ctx.order == want || error(
        "symbolic_rate(GEOS_Chem_HetUptake): order-", want, " rows only after the ",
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
        "symbolic_rate(GEOS_Chem_HetUptake): the resistor needs the T parameter, ",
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
function _row_plan(kin::GEOS_Chem_HetUptake, j::Int)
    out = Pair{Symbol,Any}[]
    if kin.second_order !== nothing
        # gates folded in via geos_chem_het_k (no separate k_{j}_on for these rows)
        push!(out, Symbol("k_", j, "_K1") => ((sc, c) -> geos_chem_het_k(kin, sc, c)))
        return out
    end
    if kin.state_second_order !== nothing
        # same fold shape, but the educt is a STATE species: k_K2 returns the
        # BARE second-order row constant kII (gates + terms + kIIR1Ltd, tail
        # NOT folded) — the tail rides its own k_{j}_tail parameter and the
        # RHS multiplies it back, so feeding geos_chem_het_k here would count the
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
    geos_chem_het_k(kin, sc, c) -> k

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
function geos_chem_het_k(kin::GEOS_Chem_HetUptake, sc::HetScenario, c)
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
surface terms + the kIIR1Ltd fold, WITHOUT the tail.  `geos_chem_het_k` multiplies
the tail back on top (full-k Fortran-ref semantics); the refresh plan lowers
this bare value into `k_{j}_K2` so the RHS's own `k_{j}_tail` factor counts
the θ fraction exactly once.  The kIIR1Ltd argument order follows
`kin.kii_limiting`: :mw_species (halide) passes (mw_species, educt) — the
uptaking gas limits; :educt (P4 SO2uptkby*) passes (educt, mw_species) —
the oxidant educt limits, SO2 abundant (the Fortran's own order at
:1237/:1262/:1287/:1312).
"""
function _state_kii(kin::GEOS_Chem_HetUptake, sc::HetScenario, c)
    _gates_on(kin, sc) || return 0.0
    k1 = 0.0
    for t in kin.terms
        k1 += _term_k(t, sc, c, kin.mw)
    end
    cg = kin.kii_limiting === :educt ? get(c, kin.state_second_order, 0.0) :
                                     get(c, kin.mw_species, 0.0)
    ce = kin.kii_limiting === :educt ? get(c, kin.mw_species, 0.0) :
                                     get(c, kin.state_second_order, 0.0)
    return kiir1_ltd(cg, ce, k1)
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
