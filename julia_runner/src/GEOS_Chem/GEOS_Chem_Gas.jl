# GEOS_Chem_Gas.jl — GEOS-Chem fullchem gas-phase rate-law family for ChemMechSim,
# as a STANDALONE extension module (the standalone-family pattern: no ChemMechSim
# source file is modified). Lives in the kpp-cantera-converter_geoschem
# repository; loads into any unmodified ChemMechSim via
#
#     include("../Photolysis.jl")          # shared core FIRST (see below)
#     include("GEOS_Chem_Gas.jl"); using .GEOS_Chem_Gas
#     mech = load_mechanism("../mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml";
#                           rate_type_handlers = geos_chem_gas_handlers())
#
# == Module dependency choice ==============================================
# geoschem_fullchem_tuvx.yaml mixes the six gc-* custom-rate rows with 177
# wrf-photolysis rows and 1 native three-body row (O + O2 + M => O3 + M; the
# 2026-10-29 chemmechsim-dialect re-freeze keeps catalyst rows verbatim, so
# the 110 converted three-body rows of the old freeze are plain arrhenius
# now).
# Since 2026-11-06 photolysis arrives via the SHARED top-level module
# src/Photolysis.jl (module PhotolysisCore — the family-neutral photolysis
# core), which the ENTRY POINT preloads before this file; this module imports
# and re-exports it. The plain GEOS-family three-body/falloff rows carry no
# `efficiencies`/`default-efficiency` keys, so they fall back to ChemMechSim's
# built-in parsers — behaviorally identical for plain rows (equivalence pinned
# by the three-body fallback testset in test_geos_rates.jl). WRF-only handler
# keys (wrf-*, three-body/falloff overrides, sigmoid/tunneling) are NOT part
# of the gc table — no GEOS-family mechanism uses them (verified by grep of
# mechanisms/geoschem_*); sessions needing both families include BOTH roots
# next to one preloaded Photolysis and merge the handler tables (worker.jl).
#
# == Expected handler census (frozen YAML, geoschem_fullchem_tuvx.yaml) =====
#   gc-troe-branch    95   (54 branch: GC_NIT 21 + GC_ALK 21 + GC_RO2NO_A2 6
#                           + GC_RO2NO_B2 6; 41 plain: GCJPLPR_aa 1 + _aba 7
#                           + _abab 24 + _abcabc 3 + GC_PAN_abab 2 + GC_PAN_acac 4)
#   gc-jpl            13   (9 eq GCJPLEQ_acabab + 4 ac GCJPLAC_ababac)
#   gc-rational-M     14   (12 GC_EPO_a + 1 GC_GLYXNO3_ac + 1 GC_DMSOH_acac)
#   gc-arr-mobius     10   (4 GC_ISO1/2 + 2 GC_TBRANCH_1 + 2 GC_GLYCOH + 2 GC_HACOH)
#   gc-ho2ho2          1   (GC_HO2HO2_acac)
#   gc-tunneling-plus  2   (TUNPLUS_abcde)
#   plus 177 wrf-photolysis (shared module), 652 native arrhenius, 1 three-body.
#
# == Units / conventions (kpp_cantera_converter/parsers/rate_registry/CLAUDE.md,
#    the binding schema contract) ===========================================
#   * YAML units block: {length: cm, time: s, quantity: molec,
#     activation-energy: K}. KPP parameters are CGS (cm, molec, s) with Ea in
#     Kelvin (GEOS-Chem R = 1 — never double-convert; θ is materialized in K
#     and exp(-θ/T) closes over T in K).
#   * The bath [M] is the runtime total number density, taken as
#     ChemMechSim._meff(ctx, Dict()) (sum over all species, α = 1) — no
#     explicit M in any gc-* equation.
#   * Every A-factor is converted at load time via convert_afactor with its own
#     physical order (NOT necessarily the reaction order — the branch-mode Troe
#     cores and the eq-mode association run at fixed orders; see per-struct
#     docs). The per-order CGS→SI factor is X^(order-1) with X = 6.02214076e17
#     (N_A/1e6); conc (molec/cm³ → mol/m³) is factor X^-1 = convert_afactor at
#     order 0.
#   * `scale` (all classes, default 1.0) multiplies the FINAL k — the KPP
#     trailing-scalar hoist (e.g. GC_PAN_abab(...)*0.67d0 rows).
#   * Negative intermediate values are evaluated AS-IS where intended (branch
#     numerators can go negative; `clamp: max0` / `clamp-num` apply max(·,0) /
#     min(·,1) only where the row says so). A `negative-A` flag on a row is
#     metadata only — the formula is exact already.
#   * Troe broadening uses the row's explicit N (Fortran fexp exponent); the
#     classic 0.75-1.27·log10(Fc) substitution is NEVER re-derived (GC_PAN rows
#     carry N = 1.4140560065060288 pre-expanded by the extractor).
#   * Numeric counterparts `geos_chem_k(...)` are the single-definition formulas for
#     stage-3 golden tests (canonical m-mol-s units, same structs the YAML
#     handlers build).
#
# Fortran ground truth: origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90
# (GC_ISO*, GC_EPO_a, GC_PAN_*, GC_NIT/GC_ALK, GC_HO2HO2_acac, GC_TBRANCH_1,
# GC_DMSOH_acac, GC_GLYXNO3_ac, GC_GLYCOH_*, GC_HACOH_*, GC_RO2NO_A2/B2_aca,
# GCJPLEQ_acabab, GCJPLPR_aa/aba/abab/abcabc, GCJPLAC_ababac, TUNPLUS_abcde).

module GEOS_Chem_Gas

using DynamicQuantities: @u_str
import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData, convert_afactor

# Shared photolysis core (2026-11-06): the entry point must have included
# src/Photolysis.jl (module PhotolysisCore) into the ENCLOSING scope before
# this file — one copy per session keeps a single Photolysis type identity
# (BoxCore's isa photo_type filter would silently drop rows from a second
# copy).
isdefined(parentmodule(@__MODULE__), :PhotolysisCore) ||
    error("GEOS_Chem_Gas requires the shared Photolysis module (module PhotolysisCore in src/Photolysis.jl): include \"<runner>/src/Photolysis.jl\" into the enclosing scope BEFORE this file")
import ..PhotolysisCore: Photolysis, photolysis_handler

export GcTroeBranch, GcJpl, GcRationalM, GcArrMobius, GcHo2ho2, GcTunnelingPlus,
       geos_chem_gas_handlers, geos_chem_k
# Re-export the shared photolysis surface so GEOS-side callers (drivers,
# tests, the worker) never need a second include.
export Photolysis


# —— module shards (laws/symbolic/parse in definition order; the 2026-11-01——
# stage-b split is semantic since 2026-11-05 — golden suites are the gate)
include("gas/laws.jl")
include("gas/symbolic.jl")
include("gas/parse.jl")

end # module GEOS_Chem_Gas
