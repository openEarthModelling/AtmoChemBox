function _validate_environment(sc)
    isfinite(sc.T) && sc.T > 0 && isfinite(sc.NUMDEN) && sc.NUMDEN > 0 &&
        isfinite(sc.RELHUM) && sc.RELHUM >= 0 ||
        throw(ArgumentError("Expected positive T (K), NUMDEN (molecule/cm³) and nonnegative RH (%)"))
    bins = (sc.xArea, sc.xRadi, sc.xH2O, sc.xVol)
    all(v -> length(v) == length(HET_SURFACES), bins) && length(sc.KHETI_SLA) == 11 ||
        throw(ArgumentError("Expected 14 aerosol bins and 11 SLA coefficients"))
    0 <= sc.CldFr <= 1 && 0 <= sc.ClearFr <= 1 ||
        throw(ArgumentError("Cloud and clear fractions must be in [0, 1]"))
    valid(x) = isfinite(x) && x >= 0
    all(v -> all(valid, v), bins) && all(valid, sc.KHETI_SLA) &&
        all(valid, (sc.aLiq, sc.rLiq, sc.aIce, sc.rIce, sc.aClArea, sc.aClRadi, sc.aClVol)) ||
        throw(ArgumentError("Geometry and SLA coefficients must be finite and nonnegative"))
end

struct RowRate
    key::Tuple{String,Symbol,Symbol,Symbol}
    source::Symbol
    k_cgs::Float64
    k_si::Float64
    parts::Vector{Contribution}
end

_environment(sc::HetScenario) = sc
_environment(sc::HgScenario) = sc.met

"Hold only coefficients and environmental inputs. Mass action stays in the live RHS."
function snapshot(rows, scenario, c)
    _validate_environment(_environment(scenario))
    cache = Dict{Symbol,Any}()
    rates = RowRate[]
    for row in rows
        k, parts = coefficient(row.law, scenario, c, cache)
        k_si = k * ODE_X^(row.order - 1)
        isfinite(k_si) && k_si >= 0 ||
            throw(ArgumentError("invalid rate $k at $(source_key(row))"))
        push!(rates, RowRate(source_key(row), source_id(row), k, k_si, parts))
    end
    return rates
end

function _values(run, rates)
    length(rates) == length(run.rows) &&
        all(r.key == source_key(row) for (r, row) in zip(rates, run.rows)) ||
        throw(ArgumentError("snapshot belongs to a different set of channels"))
    vals = map(run.inputs) do input
        rate = rates[input.row]
        input.part == 0 && return rate.k_si
        input.part <= length(rate.parts) || throw(ArgumentError("missing term for $(rate.source)"))
        part = rate.parts[input.part]
        geometry(run.rows[input.row].law, part) == input.instance ||
            throw(ArgumentError("misbound face for $(rate.source)"))
        input.field === :area && return part.area
        input.field === :velocity && return part.velocity
        return part.frequency
    end
    all(v -> isfinite(v) && v >= 0, vals) || throw(ArgumentError("invalid interface inputs"))
    return vals
end

function _lower(mech, rows; disabled=false, checks=false, volume=nothing)
    plan = _assemble(mech, rows; checks, volume)
    names = [v.name for v in plan.inputs]
    box = BoxCore.lower_box(mech; photo_type=Photolysis, interfaces=plan.model, volume,
                            required_inputs=disabled ? Symbol[] : names)
    allunique(names) && all(n -> haskey(box.pindex, String(n)), names) ||
        throw(ArgumentError("missing or duplicated refresh parameter"))
    return (; box, plan..., names, disabled)
end

function load_box(path; backend=default_backend(path), disabled=false, volume=nothing)
    if backend === :legacy
        host = parentmodule(@__MODULE__)
        isdefined(host, :GEOS_Chem_Het) || throw(ArgumentError("load the legacy host first"))
        het = host.GEOS_Chem_Het
        box = BoxCore.load_and_lower(path; rate_handlers=host.het_box_handlers(),
            photo_type=Photolysis, volume, het_type=Union{het.GEOS_Chem_HetUptake, het.GEOS_Chem_KMT,
                het.GEOS_Chem_KCld, het.GEOS_Chem_So2MP, het.GEOS_Chem_CloudMDL})
        return (; box, model=nothing, disabled)
    end
    backend === :interfaces || throw(ArgumentError("unknown backend $backend"))
    data = inventory(path)
    return _lower(data.mech, data.rows; disabled, volume)
end

function refresh_layer(run; scenario, dt=60.0, temperature, on_refresh=nothing, deplete=false)
    run.disabled && throw(ArgumentError("uptake disabled for this box"))
    isnothing(scenario) && throw(ArgumentError("supply a scenario or set disabled=true"))
    dt = Float64(dt)
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be positive and finite"))
    if isnothing(run.model)
        deplete && throw(ArgumentError("the legacy driver owns its depletion callback"))
        het = parentmodule(@__MODULE__).GEOS_Chem_Het
        return het.geos_chem_het_layer(run.box; scenario, dt)
    end
    sys = run.box.sys
    gas = run.box.gas
    species, indices = gas.names, gas.index
    baths = unique(r.bath for r in run.rows if !isnothing(r.bath))
    by_id = Dict(sp.id => sp.name for sp in run.box.mech.species)
    consumers = [(i, indices[row.bath], bath_consumption(row),
                  [by_id[id] => n for (id, n) in run.box.mech.reactions[row.yaml_index].reactants])
                 for (i, row) in enumerate(run.rows) if deplete && !isnothing(row.bath)]
    flux = Dict(idx => 0.0 for (_, idx, _, _) in consumers)
    residual = zeros(length(species))
    symbols = [run.box.pindex[String(name)] for name in run.names]
    assign! = setp(sys, symbols)
    function values_at(t, c)
        sc = scenario isa Function ? (applicable(scenario, t, c) ? scenario(t, c) : scenario(t)) : scenario
        _environment(sc).T == temperature ||
            throw(ArgumentError("interface and gas temperatures differ at $t s"))
        for educt in baths
            haskey(sc.educt_conc, educt) ||
                throw(ArgumentError("missing external concentration for $educt at $t s"))
            deplete && get(c, educt, nothing) != sc.educt_conc[educt] &&
                throw(ArgumentError("depletion requires live $educt at $t s"))
        end
        rates = snapshot(run.rows, sc, c)
        vals = _values(run, rates)
        for idx in keys(flux)
            flux[idx] = 0.0
        end
        for (i, idx, ν, orders) in consumers
            flux[idx] += ν * rates[i].k_cgs * prod(c[name]^n for (name, n) in orders)
        end
        isnothing(on_refresh) || on_refresh(t, rates)
        return vals
    end
    function init(u0)
        fill!(residual, 0.0)
        c = Dict{String,Float64}(nm => u0[nm] * ODE_X for nm in species if haskey(u0, nm))
        return symbols .=> values_at(0.0, c)
    end
    function apply!(integ)
        # Only stripped, step-depleted baths use the previous tick's Euler flux.
        for (idx, x) in flux
            BoxCore.withdraw!(gas, integ.u, idx, x * dt / ODE_X, residual)
        end
        c = Dict(nm => gas(integ.u, i) * ODE_X for (i, nm) in enumerate(species))
        assign!(integ, values_at(integ.t, c))
        return nothing
    end
    grid = Ref(0.0:dt:0.0)
    function tstops(t_end)
        grid[] = 0.0:dt:t_end
        return collect(grid[])
    end
    cb = DiscreteCallback((u, t, integ) -> insorted(t, grid[]), apply!; save_positions=(false,false))
    return (; init, cb, tstops, temperature, owner=sys)
end

"Report the live SI progress and net sources alongside the pre-limit contributions."
function source_diagnostics(run, u, t, rates; source_id, temperature)
    i = findfirst(r -> r.source === source_id, rates)
    isnothing(i) && throw(ArgumentError("unknown source $source_id"))
    row = run.rows[i]
    inputs = Dict(zip(run.names, _values(run, rates)))
    name = row.law isa Union{UptakeLaw,SeaSaltTransfer} ? row.law.mw_species :
        first(split(row.equation))
    gas = Gas(run.model.air, name)
    d = diagnostics(run.model, BoxCore.raw_state(run.box.gas, u), t; source_id, gas, temperature, inputs)
    rate = rates[i]
    return (; row.mechanism, row.variant, row.source, row.channel, row.yaml_index,
            row.order, rate.k_si, rate.k_cgs, rate.parts, R=sum(s.R for s in d.steps), d...)
end
