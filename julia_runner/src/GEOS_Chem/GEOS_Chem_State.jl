# GEOS_Chem_State.jl — the GEOS-Chem env-computation subsystem (restructure
# stage ②b, 2026-11-05): HetScenario (the State_Het analog) + the SET_SO2
# equilibrium/derivation chain (segments ①-⑥ capped by `statechain`) + the
# scenario machine (prescribed/diurnal/so2mp + the KPP timeline header
# constants).  Everything here is environmental STATE computation — no
# ChemMechSim dependency, no rate law.
#
# Two load modes:
#   * HOSTED (the default): GEOS_Chem_Het.jl (module GEOS_Chem_Het) includes
#     this file once at the top of its shard chain, `using`s this module and
#     re-exports its public surface, so every downstream `GEOS_Chem_Het.X`
#     access resolves exactly as before the split.
#   * STANDALONE: include("GEOS_Chem_State.jl"); using .GEOS_Chem_State —
#     the chain is self-contained (stage ②a moved the shared aqueous
#     substrate INTO state/; the chain has no law-side references).
#
# HOSTING CONTRACT: once GEOS_Chem_Het.jl has included this file, it must
# NOT be included again in the same session (neither re-hosted nor
# standalone) — a second include redefines the submodule out from under
# GEOS_Chem_Het's `using`/`import` bindings.
#
# Include order (verbatim relative order from the former interleaved
# GEOS_Chem_Het chain — the ②b extraction is order-preserving for these
# eight shards):
#   common       constants + HetScenario + Fortran-exact SafeDiv + the ②a
#                shared substrate (_coth/_reactodiff_corr)
#   aq_chain     R_AQ/MINDAT_VV/_set_so2_open/_kcl_chain — the SET_SO2
#                solved core (②a; consumed by het/kcld.jl AND the chain)
#   met → … → so2_chain   the SET_SO2 derivation chain ①-⑥ + the
#                `statechain` composition capstone (Gap 3, 2026-11-03)
#   scenarios    prescribed/diurnal/so2mp scenario machine + the KPP
#                timeline header CONSTANTS (tests/test_kpp_phase1_export.py
#                greps THIS shard's path for the header literal)

module GEOS_Chem_State

export HetScenario, HET_SURFACES, with_overrides, statechain,
       prescribed_scenario, so2mp_scenario, scenario_fun, relhum_t,
       state_scenario, deplete_scenario

include("state/common.jl")     # constants + HetScenario + _safe_div + the ②a
                              # substrate (_coth/_reactodiff_corr)
include("state/aq_chain.jl")  # ②a substrate: R_AQ/MINDAT_VV/_set_so2_open/
                              # _kcl_chain (the SET_SO2 solved core)
include("state/met.jl")       # SET_SO2 chain ① met: LWC/AIRDEN/P_atm
include("state/ions.jl")      # ② ten ion-balance inputs + ③ metals
include("state/hplus.jl")     # ④ GET_HPLUS Newton + its own constants
include("state/halides.jl")   # ⑤ halide/sea-salt + ⑤b cloud + ⑤c S(IV)
include("state/so2_chain.jl") # ⑥ gamma_SO2 chain + composition capstone
                              # (the exported statechain(sc, c) — Gap 3)
include("state/scenarios.jl") # prescribed/diurnal/so2mp scenario machine +
                              # the KPP timeline header constants
                              # (2026-11-05, verbatim from drivers/het_box.jl;
                              # the dump row is shared by both backends)
include("state/timeline.jl")

end # module GEOS_Chem_State
