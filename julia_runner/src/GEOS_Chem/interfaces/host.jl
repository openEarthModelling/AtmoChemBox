function _input_names(model)
    names = Symbol[]
    for inst in model.instances
        if inst.id === :cloud
            push!(names, interface_parameter(inst, :coefficient; step_id=:uptake))
        else
            push!(names, interface_parameter(inst, :area),
                  interface_parameter(inst, :velocity; step_id=:uptake))
        end
    end
    return names
end

function _values(parts)
    values = Float64[]
    for face in parts.surfaces
        push!(values, face.area, face.velocity)
    end
    push!(values, parts.cloud)
    all(x -> isfinite(x) && x >= 0, values) || throw(ArgumentError("invalid R784 coefficient"))
    return values
end

"""Load a fullchem box. The opt-in backend replaces R784.c1 and retains all other rows."""
function load_box(path; backend=:legacy, disabled=false)
    backend in (:legacy, :interfaces) || throw(ArgumentError("unknown backend $backend"))
    recipe = backend === :interfaces ? load_recipe(path) : nothing
    mech = load_mechanism(path; rate_type_handlers=het_box_handlers())
    if backend === :legacy
        model = nothing
        names = Symbol[]
    else
        length(mech.reactions) == 1089 ||
            throw(ArgumentError("expected all 1089 fullchem rows before replacing R784"))
        off = Het.HetScenario(xArea=zeros(length(Het.HET_SURFACES)), CldFr=0.0, ClearFr=1.0,
                              aLiq=0.0, aIce=0.0)
        model = compile_r784(mech, recipe, off; checks=false)
        names = _input_names(model)
    end
    box = BoxCore.lower_box(mech; photo_type=Photolysis, het_type=HET_TYPES, interfaces=model,
                            required_inputs=disabled ? Symbol[] : names)
    if backend === :interfaces
        length(box.hets) == 122 && all(h -> h.j != recipe.yaml_index, box.hets) ||
            throw(ArgumentError("incomplete or duplicate ownership of fullchem uptake rows"))
    end
    return (; box, model, recipe, names, disabled)
end

"""Use a single scenario snapshot for the retained rows and the interface parameters."""
function refresh_layer(run; scenario, dt=60.0, temperature, on_refresh=nothing)
    run.disabled && throw(ArgumentError("uptake disabled for this box"))
    isnothing(scenario) && throw(ArgumentError("supply a scenario or set disabled=true"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be positive and finite"))
    if isnothing(run.model)
        return Het.geos_chem_het_layer(run.box; scenario, dt=Float64(dt))
    end
    function values(t, sc)
        sc.T == temperature || throw(ArgumentError("R784 and gas temperatures differ at $t s"))
        parts = contributions(run.recipe, sc)
        vals = _values(parts)
        isnothing(on_refresh) || on_refresh(t, parts)
        return vals
    end
    extra = (; names=run.names, species=["NO2"], values)
    layer = Het.geos_chem_het_layer(run.box; scenario, dt=Float64(dt), extra)
    return (; layer..., temperature)
end

"""Report the current NO₂ flux using the last held snapshot and live gas concentrations."""
function source_diagnostics(run, u, t, parts; temperature)
    recipe = run.recipe
    isnothing(recipe) && throw(ArgumentError("source diagnostics require backend=:interfaces"))
    key(f) = (f.id, f.term_id)
    map(key, parts.surfaces) == map(key, recipe.surfaces) ||
        throw(ArgumentError("snapshot bins differ from $(recipe.source)"))
    gas = Gas(run.model.air, :NO2)
    inputs = Dict(zip(run.names, _values(parts)))
    d = diagnostics(run.model, u, t; source_id=recipe.source, gas, temperature, inputs)
    faces = Dict(f.id => f for f in parts.surfaces)
    steps = map(d.steps) do step
        if step.instance_id === :cloud
            return (; step..., term_id=recipe.cloud.term_id)
        end
        face = faces[step.instance_id]
        return (; step..., face.term_id, face.gamma)
    end
    return (; recipe.mechanism, recipe.variant, recipe.channel, recipe.yaml_index,
            faces=parts.surfaces, cloud=parts.cloud, d..., steps)
end
