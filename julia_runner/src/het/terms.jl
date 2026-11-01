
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

