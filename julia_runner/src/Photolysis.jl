# src/Photolysis.jl — the cross-family photolysis rate type (shared core).
#
# Hosting contract (2026-11-06, replaces the old GEOS_Chem_Gas-hosts-WRF_Chem
# contract): ENTRY POINTS include this file into their scope ONCE, BEFORE any
# family root (GEOS_Chem_Gas / WRF_Chem / GEOS_Chem_Het); family roots reach it
# via `import ..PhotolysisCore`. Two copies of this module in one session = two
# distinct types = silent row loss in BoxCore's `isa photo_type` filter — never
# nest it inside another module.
#     include("<runner>/src/Photolysis.jl")
#     include("<runner>/src/GEOS_Chem/GEOS_Chem_Gas.jl"); using .GEOS_Chem_Gas
#
# The MODULE is named PhotolysisCore, not Photolysis (one deliberate deviation
# from the 2026-11-06 plan's sketch): an enclosing binding `Photolysis` bound to
# the module itself shadows the struct for every `using`-re-export in that scope
# (Julia resolves explicit bindings over `using` candidates), so `photo_type =
# Photolysis` / `kin isa Photolysis` at entry points would silently reference
# the MODULE. With PhotolysisCore the bare name `Photolysis` resolves to the
# struct everywhere; typeof(kin) is "PhotolysisCore.Photolysis" (census strips
# the module qualifier).

module PhotolysisCore

import ChemMechSim
using ChemMechSim: AbstractKinetics, afactor

"Host photolysis metadata: `channels` are name => scale pairs into the J table;
`cap = NaN` when uncapped. One materialized s⁻¹ A-parameter (BoxCore sets the
`k_{j}_A` parameter per tick). Default A = 0 — no J data lives in the KPP tree;
J values are scenario inputs."
struct Photolysis <: AbstractKinetics
    channels::Vector{Pair{String,Float64}}
    cap::Float64
    A::Float64
end

ChemMechSim.needs_T(::Photolysis) = false
ChemMechSim.paramspec(kin::Photolysis) = (afactor(:A, "", 0.0),)
ChemMechSim.body(kin::Photolysis) = (A, T) -> A

"wrf-photolysis YAML row handler (key name is frozen in the mechanisms)."
function photolysis_handler(rxn, reactants, name_to_id, ctx)
    ord = sum(values(reactants))
    ord == 1 || error("photolysis \"$(rxn["equation"])\" has order $ord (expected 1)")
    channels = Pair{String,Float64}[]
    for ch in rxn["channels"]
        push!(channels, String(ch["name"]) => Float64(ch["scale"]))
    end
    cap = haskey(rxn, "cap") ? Float64(rxn["cap"]) : NaN
    Photolysis(channels, cap, 0.0)
end

export Photolysis, photolysis_handler

end # module
