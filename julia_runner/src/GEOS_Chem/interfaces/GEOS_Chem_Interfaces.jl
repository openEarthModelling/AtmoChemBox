module GEOS_Chem_Interfaces

using ChemMechSim
using ChemMechSim.Interfaces
using YAML, SHA
import ..BoxCore
import ..PhotolysisCore: Photolysis
import ..GEOS_Chem_Het as Het
import ..het_box_handlers

include("recipe.jl")

const HET_TYPES = Union{Het.GEOS_Chem_HetUptake, Het.GEOS_Chem_KMT, Het.GEOS_Chem_KCld,
                        Het.GEOS_Chem_So2MP, Het.GEOS_Chem_CloudMDL}

function _bind_row(air, recipe, row)
    row in eachindex(air.mech.reactions) || throw(ArgumentError("missing R784 row $row"))
    no2, hno3, hno2 = (Gas(air, name) for name in (:NO2, :HNO3, :HNO2))
    rx = air.mech.reactions[row]
    law = rx.kinetics
    law isa Het.GEOS_Chem_HetUptake && Symbol(law.function_name) === recipe.rate_function &&
        law.mw_species == "NO2" && law.mw == recipe.mw && length(law.terms) == 7 &&
        isempty(law.gates) && isnothing(law.second_order) && isnothing(law.state_second_order) &&
        law.tail === :none && isempty(rx.meta.orders) && rx.reverse_policy isa ChemMechSim.Irreversible &&
        rx.reactants == Dict(no2.species.id=>1.0) &&
        rx.products == Dict(hno3.species.id=>0.5, hno2.species.id=>0.5) ||
        throw(ArgumentError("row $row does not match $(recipe.source).$(recipe.channel)"))
    return no2, hno3, hno2
end

"""Replace exactly one NO₂ uptake channel. The cloud coefficient is already grid averaged."""
function compile_r784(mech, recipe::Recipe, scenario; row=recipe.yaml_index, checks=true)
    air = GasPhase(:air, mech)
    no2, hno3, hno2 = _bind_row(air, recipe, row)
    function channel(material, law)
        step = InterfaceReaction(:uptake, [no2=>1], [hno3=>0.5, hno2=>0.5], law;
            source_id=recipe.source, path_id=recipe.channel, balance=:lumped,
            families=Dict(:N=>Dict(no2=>1, hno3=>1, hno2=>1)), external=Dict(:H2O=>-0.5),
            reason="The frozen mechanism omits water from NO₂ hydrolysis and supplies no element table.")
        return Interface(material; adjacent=(air,), reactions=[step])
    end
    parts = contributions(recipe, scenario)
    instances = InterfaceInstance[]
    materials = Dict{Tuple{Int,Float64},Interface}()
    for face in parts.surfaces
        material = get!(materials, (face.term_id, face.velocity)) do
            channel(Symbol(:term_, face.term_id), Uptake(no2, Velocity(face.velocity)))
        end
        push!(instances, InterfaceInstance(face.id, material; area_per_volume=face.area))
    end
    cloud = channel(:cloud, Coefficient(parts.cloud, Dict(no2=>1)))
    push!(instances, InterfaceInstance(:cloud, cloud))
    return couple(air, instances; replaces=Dict(row=>recipe.source), checks)
end

include("host.jl")

end
