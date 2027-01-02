"""定容气箱按 MTK 实际槽位存放物种名。gas(u, i) 从原始向量读取 mol/m³。"""
struct GasLayout
    names::Vector{String}
    index::Dict{String,Int}
    volume::Float64
    normalized::Bool
    unit::Symbol
    scale::Float64
end

(gas::GasLayout)(u, i) = u[i] / gas.scale
(gas::GasLayout)(u) = u ./ gas.scale
raw_state(gas::GasLayout, concentration) = concentration .* gas.scale

const HAS_STATE_LAYOUT = isdefined(ChemMechSim, :state_layout)

function volume_options(volume)
    isnothing(volume) && return (;)
    v = Float64(volume)
    isfinite(v) && v > 0 || throw(ArgumentError("box volume must be finite and positive (m³)"))
    return HAS_STATE_LAYOUT ? (; volume=v, reference_volume=v) : (;)
end

function gas_layout(sys, mech, phase, volume)
    vars = unknowns(sys)
    if HAS_STATE_LAYOUT
        layout = ChemMechSim.state_layout(sys)
        v = layout.volume
        !isnothing(v) && isfinite(v) && v > 0 ||
            throw(ArgumentError("BoxCore requires a fixed positive gas volume"))
        isnothing(volume) || v == volume || throw(ArgumentError("box and core volumes differ"))
        layout.reference_volume == v ||
            throw(ArgumentError("BoxCore requires equal gas and reference volumes"))
        names = fill("", length(vars))
        for slot in layout.slots
            i = slot.index
            slot.kind === :gas && slot.phase === phase && slot.instance === phase &&
                slot.unit === :mol && checkbounds(Bool, vars, i) &&
                isequal(vars[i], slot.variable) && isempty(names[i]) ||
                throw(ArgumentError("invalid gas slot for $(slot.species) in $phase"))
            names[i] = slot.species
        end
        Set(names) == Set(sp.name for sp in mech.species) ||
            throw(ArgumentError("incomplete or non-gas box state"))
        normalized, unit, scale = layout.normalized, :mol, v
    else
        names = String.(getname.(vars))
        v = Float64(something(volume, 1.0))
        normalized, unit, scale = isnothing(volume), :mol_m3, 1.0
    end
    allunique(names) || throw(ArgumentError("duplicate box species"))
    return GasLayout(names, Dict(n => i for (i,n) in enumerate(names)), v, normalized, unit, scale)
end

function initial_pairs(box, u0)
    length(u0) == length(box.gas.names) ||
        throw(ArgumentError("supply a concentration for every box state"))
    pairs = [box.byname[name] => raw_state(box.gas, c) for (name, c) in u0]
    all(pair -> isfinite(last(pair)) && last(pair) >= 0, pairs) ||
        throw(ArgumentError("initial concentrations must be finite and nonnegative"))
    return pairs
end

# A trace withdrawal can be smaller than one ULP of the reservoir. Carry the
# rounding error to the next tick, but never carry unmet demand past depletion.
function withdraw!(gas::GasLayout, u, idx, concentration, residual)
    before = u[idx]
    delta = raw_state(gas, concentration) + residual[idx]
    after = max(before - delta, 0.0)
    residual[idx] = iszero(after) ? 0.0 : delta - (before - after)
    u[idx] = after
end
