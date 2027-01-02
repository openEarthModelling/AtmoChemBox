# Only explicit material tracers carry these families. PSO4, PHMS, LHMS and
# PH2SO4 are production/loss counters. Alkalinity is in equivalents.
const FAMILIES = Dict(
    :N  => ("NO2", "NO3", "N2O5", "HNO2", "HNO3", "NIT", "NITs", "BrNO3",
            "ClNO2", "ClNO3", "IONO", "IONO2"),
    :S  => ("SO2", "SO4", "SO4s", "HMS"),
    :Cl => ("Cl2", "BrCl", "ClNO2", "ClNO3", "HOCl", "ICl", "HCl", "SALACL", "SALCCL"),
    :Br => ("Br2", "BrCl", "BrNO3", "HOBr", "IBr", "HBr", "BrSALA", "BrSALC"),
    :I  => ("HI", "HOI", "AERI", "ISALA", "ISALC", "I2O2", "I2O3", "I2O4",
            "IONO", "IONO2", "IBr", "ICl"))

family_weight(names, name) = name ∉ names ? 0.0 :
    name in ("N2O5", "Cl2", "Br2", "I2O2", "I2O3", "I2O4") ? 2.0 : 1.0

bath_consumption(row) = row.law isa SeaSaltTransfer && row.law.div_o3 ? 2.0 : 1.0

function _ledger(row, lhs, rhs)
    refs = union(keys(lhs), keys(rhs))
    families = Dict{Symbol,Dict{Gas,Float64}}()
    if row.law isa HgUptake
        families[:Hg] = Dict(ref => 1.0 for ref in refs)
    else
        for (family, names) in FAMILIES
            row.bath in names && continue
            # NO₂ is an oxidant with no nitrogen product in this empirical SO₂ row.
            family === :N && row.rate_function == "SO2uptkbyNO2" && continue
            weights = Dict(ref => family_weight(names, ref.species.name) for ref in refs)
            any(>(0), values(weights)) && (families[family] = weights)
        end
    end
    external = if !isnothing(row.bath)
        Dict(Symbol(row.bath) => -bath_consumption(row))
    elseif row.rate_function == "NO2uptk1stOrdAndCloud"
        Dict(:H2O => -0.5)
    end
    reason = "The freeze omits elemental compositions. Only listed tracer families are verified."
    return (; balance=:lumped, reason, families, external)
end

function _stoichiometry(row, rx, gases)
    isempty(rx.meta.orders) && rx.reverse_policy isa ChemMechSim.Irreversible &&
        sum(values(rx.reactants)) == row.order ||
        throw(ArgumentError("unexpected orders or reverse rate at $(source_id(row))"))
    orders = Dict(gases[i] => n for (i, n) in rx.reactants)
    lhs = copy(orders)
    rhs = Dict{Gas,Float64}()
    for (i, n) in rx.products
        if n < 0
            # Negative SALAAL/SALCAL returns affect consumption, never kinetic order.
            lhs[gases[i]] = get(lhs, gases[i], 0.0) - n
        else
            rhs[gases[i]] = n
        end
    end
    return (; lhs, rhs, orders, ledger=_ledger(row, lhs, rhs))
end

struct Input
    name::Symbol
    row::Int
    part::Int
    field::Symbol
    instance::Symbol
end

function _assemble(mech, rows; checks=false, volume=nothing)
    allunique(source_key, rows) && allunique(r -> r.yaml_index, rows) ||
        throw(ArgumentError("duplicate source or reaction index"))
    air = GasPhase(:air, mech)
    gases = Dict(sp.id => Gas(air, sp.name) for sp in mech.species)
    groups = Dict{Symbol,Vector{InterfaceReaction}}()
    positions = Dict{Tuple{Symbol,Symbol},Tuple{Int,Int}}()
    replaced = Dict{Int,Symbol}()
    for (i, row) in enumerate(rows)
        rx = mech.reactions[row.yaml_index]
        rx.kinetics === row || throw(ArgumentError("wrong declaration for $(source_id(row))"))
        id = source_id(row)
        replaced[row.yaml_index] = id
        (; lhs, rhs, orders, ledger) = _stoichiometry(row, rx, gases)
        function add(instance, j, law)
            step = InterfaceReaction(id, lhs, rhs, law; ledger...)
            push!(get!(groups, instance, InterfaceReaction[]), step)
            positions[instance, id] = (i, j)
        end
        if row.law isa UptakeLaw && isnothing(row.law.educt)
            # This shape is fixed even when every gate is closed.
            parts = coefficient(row.law, HetScenario(), Dict{String,Float64}(), Dict{Symbol,Any}()).parts
            for (j, p) in enumerate(parts)
                law = p.kind === :cloud ? Coefficient(0.0, orders) :
                                          Uptake(only(keys(lhs)), Velocity(0.0))
                add(geometry(row.law, p), j, law)
            end
        else
            # One final coefficient for a row limited across faces, or a volume process.
            add(:volume, 0, Coefficient(0.0, orders))
        end
    end
    instances, inputs = InterfaceInstance[], Input[]
    materials = Dict{Tuple,Interface}()
    for (id, steps) in sort!(collect(groups); by=first)
        surface = first(steps).law isa Uptake
        material = get!(materials, (surface, Tuple(rx.id for rx in steps))) do
            Interface(id; adjacent=(air,), reactions=steps)
        end
        inst = InterfaceInstance(id, material; area_per_volume=0.0)
        push!(instances, inst)
        if surface
            i, j = positions[id, first(steps).id]
            push!(inputs, Input(interface_parameter(inst, :area), i, j, :area, id))
        end
        field = surface ? :velocity : :coefficient
        for rx in steps
            i, j = positions[id, rx.id]
            name = interface_parameter(inst, field; step_id=rx.id)
            push!(inputs, Input(name, i, j, field, id))
        end
    end
    model = couple(air, instances; replaces=replaced, checks, BoxCore.volume_options(volume)...)
    return (; model, inputs, rows)
end
