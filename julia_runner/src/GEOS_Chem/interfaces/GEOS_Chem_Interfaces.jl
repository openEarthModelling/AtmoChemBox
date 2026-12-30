module GEOS_Chem_Interfaces

using ChemMechSim
using ChemMechSim.Interfaces
using ModelingToolkit: getname, unknowns, setp
using SciMLBase: DiscreteCallback
import ..BoxCore
import ..PhotolysisCore: Photolysis
import ..GEOS_Chem_Gas: geos_chem_gas_handlers

# Reference tests can load both backends in one process. Keep one scenario type.
if isdefined(parentmodule(@__MODULE__), :GEOS_Chem_Het)
    import ..GEOS_Chem_Het: GEOS_Chem_State
else
    include("../GEOS_Chem_State.jl")
end
using .GEOS_Chem_State
import .GEOS_Chem_State: ODE_X, KPP_STATEHET_COLS, KPP_TIMELINE_HEADER,
    T0, P0, C_AIR, PPB, ACL_IDX, _SURF_IDX,
    AVO, CON_ATM_BAR, CRITRH, HET_MIN_LIFE, HET_MIN_RATE, INV_T298,
    RGASLATM, RH_50, RSTARG, R_LBAR,
    _is_safe_div, _reactodiff_corr, _safe_div, _surface, _kcl_chain, _set_so2_open

include("../het/kernels.jl")
include("../het/gammas.jl")
include("../het/terms.jl")
include("../het/parse_terms.jl")

"One term before row-wide limits. Frequency in s⁻¹, area in m⁻¹ and velocity in m/s."
Base.@kwdef struct Contribution
    term_id::Int
    id::Symbol
    frequency::Float64
    area::Float64 = 0.0
    velocity::Float64 = 0.0
    gamma::Union{Missing,Float64} = missing
    branch::Float64 = 1.0
    kind::Symbol = :surface
    parameterization::Symbol = :none
end

include("uptake.jl")
include("volume.jl")
include("hg.jl")
include("freezes.jl")
include("inventory.jl")
include("compile.jl")
include("host.jl")

end
