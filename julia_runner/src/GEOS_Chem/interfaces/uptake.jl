struct UptakeLaw
    mw_species::String
    mw::Float64
    terms::Vector{Union{HetSurfaceTerm,HetCloudTerm,HetN2O5Term}}
    gates::Vector{Symbol}
    educt::Union{Nothing,String}
    dynamic::Bool
    educt_limiting::Bool
    tail::Symbol
end

function parse_uptake(row::AbstractDict)
    eq = String(row["equation"])
    halide = row["type"] == "gc-het-halide-uptake"
    halide || row["type"] == "gc-het-uptake" || throw(ArgumentError("$eq is not an uptake row"))
    p = row["het-params"]
    allowed = ("function", "mw", "mw-species", "terms", "gates", "second-order",
               "state-second-order", halide ? "tail" : "kii-limiting")
    extra = setdiff(keys(p), allowed)
    isempty(extra) || throw(ArgumentError("$eq has unknown uptake fields $extra"))

    gas, mw = String(p["mw-species"]), Float64(p["mw"])
    isfinite(mw) && mw > 0 || throw(ArgumentError("$eq needs a positive molecular weight"))
    dynamic = haskey(p, "state-second-order")
    dynamic && haskey(p, "second-order") && throw(ArgumentError("$eq has two educt owners"))
    educt = get(p, dynamic ? "state-second-order" : "second-order", nothing)
    halide && isnothing(educt) && throw(ArgumentError("$eq requires an educt"))
    row["order"] == 1 + dynamic ||
        throw(ArgumentError("$eq kinetic order disagrees with educt ownership"))
    if !dynamic && (haskey(p, "tail") || haskey(p, "kii-limiting"))
        throw(ArgumentError("$eq requires a dynamic educt for tail or kii-limiting"))
    end
    limiting = get(p, "kii-limiting", "mw-species")
    limiting in ("mw-species", "educt") || throw(ArgumentError("$eq has unknown limiter $limiting"))
    tail = haskey(p, "tail") ? _field_symbol(p["tail"], Float64, eq, "tail") : :none
    gates = Symbol.(get(p, "gates", String[]))
    all(g -> g in (:troposphere, :stratosphere, Symbol("rh>=35"), Symbol("rh>=50")), gates) ||
        throw(ArgumentError("$eq has unknown uptake gate in $gates"))
    terms = [_parse_term(t, eq) for t in p["terms"]]
    isempty(terms) && throw(ArgumentError("$eq has no uptake contributions"))
    return UptakeLaw(gas, mw, terms, gates, educt, dynamic, limiting == "educt", tail)
end

function geometry(law::UptakeLaw, p::Contribution)
    t = law.terms[p.term_id]
    t isa HetCloudTerm && return :cloud
    t isa HetN2O5Term && return Symbol(:N2O5_, p.id)
    id = t.clear ? Symbol(p.id, :_clear) : p.id
    return t.scale_field === :none ? id : Symbol(id, :_, t.scale_field)
end

function _uptake_gate(gate::Symbol, sc)
    gate === :troposphere && return !sc.stratBox
    gate === :stratosphere && return sc.stratBox
    gate === Symbol("rh>=35") && return sc.RELHUM >= CRITRH
    gate === Symbol("rh>=50") && return sc.RELHUM >= RH_50
    throw(ArgumentError("Unknown uptake gate $gate"))
end

function _capture!(parts, t::HetSurfaceTerm, term_id, active, mw, sc, c, cache)
    active &= _term_gate_on(t.gate_field, sc)
    scale = t.clear ? sc.ClearFr : 1.0
    t.scale_field === :none || (scale *= getproperty(sc, t.scale_field))
    parameterization = t.kheti > 0 ? :KHETI_SLA :
        t.gamma.kind === :epox ? :EpoxUptkGamma_Ars_L1k :
        t.gamma.kind === :gam_o3_br ? :Gamma_O3_Br_Ars_L1k : :Ars_L1k
    for i in t.surfaces
        id = i == ACL_IDX ? :ACL : Symbol(HET_SURFACES[i])
        raw_area, radius = _surface(sc, i)
        area = raw_area * scale
        gamma, branch, frequency = missing, 0.0, 0.0
        if active && t.kheti > 0
            branch = 1.0
            frequency = area * sc.KHETI_SLA[t.kheti]
        elseif active && area > 0 && radius > 0
            gamma, outputs = eval_gamma(t.gamma, sc, c, mw, raw_area, radius)
            branch = _eval_branch(t.branch, sc, outputs)
            frequency = ars_l1k(sc, area, radius, gamma, sqrt(mw)) * branch
        end
        area *= 100.0
        velocity = iszero(area) ? 0.0 : frequency / area
        push!(parts, Contribution(; term_id, id, area, velocity, frequency, gamma, branch,
                                  parameterization))
    end
end

function _capture!(parts, t::HetCloudTerm, term_id, active, mw, sc, c, cache)
    frequency = 0.0
    if active && _term_gate_on(t.gate_field, sc)
        gl, out_l = eval_gamma(t.gamLiq, sc, c, mw, sc.aLiq, sc.rLiq)
        gi, out_i = eval_gamma(t.gamIce, sc, c, mw, sc.aIce, sc.rIce)
        frequency = cloud_het(sc, sqrt(mw), gl, gi, _eval_branch(t.brLiq, sc, out_l),
                              _eval_branch(t.brIce, sc, out_i))
    end
    parameterization = t.gamLiq.kind === :gam_o3_br ? :Gamma_O3_Br_CloudHet : :CloudHet
    push!(parts, Contribution(; term_id, id=:cloud, kind=:cloud, frequency, parameterization))
end

function _coated_capture(t::HetN2O5Term, mw, sc, c)
    fine = t.geometry == "SNA_ORG"
    nitrate, chloride = fine ? ("NIT", "SALACL") : ("NITs", "SALCCL")
    volume = fine ? sc.aClVol + sc.xVol[_SURF_IDX["ORC"]] : sc.xVol[_SURF_IDX["SSC"]]
    radius = fine ? sc.aClRadi : sc.xRadi[_SURF_IDX["SSC"]]
    (volume <= 0 || radius <= 0) && return (0.0, 0.0, 0.0, 0.0)
    gamma, yield, rp, sa = n2o5_inorgorg(sc, t.geometry, get(c, nitrate, 0.0),
                                         get(c, chloride, 0.0), mw)
    area = t.clear ? sa * sc.ClearFr : sa
    return (gamma, yield, 100.0 * area, ars_l1k(sc, area, rp, gamma, sqrt(mw)))
end

function _capture!(parts, t::HetN2O5Term, term_id, active, mw, sc, c, cache)
    id = Symbol(t.geometry)
    gamma, yield, area, capture = get!(cache, Symbol(:N2O5_, id)) do
        _coated_capture(t, mw, sc, c)
    end::NTuple{4,Float64}
    branch = t.y_scale * yield
    t.mode == "hno3" && (branch = 1.0 - branch)
    frequency = active ? capture * branch : 0.0
    velocity = iszero(area) ? 0.0 : frequency / area
    push!(parts, Contribution(; term_id, id, area, velocity, frequency, gamma, branch,
                              parameterization=:N2O5_InorgOrg))
end

"""Return the CGS row coefficient and per-face s⁻¹ contributions before the row limiter.
Use one cache per snapshot so complementary N₂O₅ channels share their original capture."""
function coefficient(law::UptakeLaw, sc::HetScenario, c, cache)
    active = all(g -> _uptake_gate(g, sc), law.gates)
    parts = Contribution[]
    k = 0.0
    for (i, term) in enumerate(law.terms)
        start = length(parts) + 1
        _capture!(parts, term, i, active, law.mw, sc, c, cache)
        k += sum(parts[j].frequency for j in start:length(parts))
    end
    if active && !isnothing(law.educt)
        gas = get(c, law.mw_species, 0.0)
        educt = get(law.dynamic ? c : sc.educt_conc, law.educt, 0.0)
        k = law.educt_limiting ? kiir1_ltd(educt, gas, k) : kiir1_ltd(gas, educt, k)
        law.dynamic || (k *= educt)
        law.tail === :none || (k *= getproperty(sc, law.tail))
    end
    return (; k, parts)
end
