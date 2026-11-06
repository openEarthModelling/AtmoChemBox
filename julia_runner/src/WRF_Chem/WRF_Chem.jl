# WRF_Chem.jl — WRF-Chem KPP rate-law family for ChemMechSim, as a STANDALONE
# extension module. Lives in the kpp-cantera-converter_geoschem repository; loads
# into any unmodified ChemMechSim via
#
#     include("../Photolysis.jl")           # shared core FIRST (see below)
#     include("WRF_Chem.jl"); using .WRF_Chem
#
# No ChemMechSim source file is modified. Three extension mechanisms are used, all
# documented Julia behavior:
#   1. NEW types + NEW generic-function methods (symbolic_rate / needs_T /
#      paramspec / body) — plain open extension.
#   2. rate_type_handlers OVERRIDES for the built-in `three-body` and `falloff` YAML
#      parsers (load_mechanism's documented override contract), adding Cantera
#      `default-efficiency` support used by the converter's catalytic-species
#      three-body workaround.
#   3. One same-signature method replacement: `ChemMechSim._parse_terms` gains `_`
#      in the species-name character class (WRF names like O1D_CB4). Julia replaces
#      the method with a warning; late binding makes the module's own `_parse_equation`
#      call sites pick it up.
#
# The wrf-photolysis rate type is NOT defined here: it lives in the family-neutral
# shared module src/Photolysis.jl (2026-11-06 extraction) — preload that module
# into the enclosing scope BEFORE this file; this module imports and re-exports it.
#
# Rate families (each matches one Fortran body, verified against the WRF sources):
#   WRF_Chem_TroeFc      — fixed-Fc Troe/Lindemann falloff: RJPL, RALKE, TROE, TROEE,
#                    TROEMS, TROEEMS, JPL_TROE, FALL, F2, usr23, usr24
#                    (F = Fc^(1/(1+(log10(Pr)/N)²)); a TROEE-type outer Arrhenius
#                    factor is absorbed into BOTH limits — Pr is invariant, exact)
#   WRF_Chem_ChemAct     — Troe + chemical activation (racm_soa_vbs k57 / racm_soa_vbs_het
#                    k63, CO+OH): the activation numerator carries NO [M] — the
#                    Fortran folds it into Pr_act only (kinf_act /[M])
#   WRF_Chem_Dransfield  — TROE2 (Dransfield 1999 OH+NO2, Pr-dependent N)
#   WRF_Chem_EP2         — additive thermal + Lindemann-saturating term (EP2, RHNO3,
#                    RK_HO_HNO3, usr5)
#   WRF_Chem_EP3         — additive thermal + [bath]-linear term (EP3, RK_2HO2, RK_2HO2_H2O,
#                    RK_CO_HO, usr8, wrfh2o; bath = total air or a named species)
#   WRF_Chem_Peroxy      — RO2 cross-reaction matrix row (cbmz peroxy())
#   WRF_Chem_Keff / WRF_Chem_Keff2 / WRF_Chem_VbsYield — NUME/DEN NOx-branching-weighted rates
#   WRF_Chem_Usr9H2O     — HO2+HO2+H2O with 1/[H2O] factor (usr9; EXTERNAL-ENV input)
#   WRF_Chem_Ho2Ho2H2O   — (RX1+RX2·M)(1+RX3·[H2O]) (RHO2HO2 / usr_HO2_HO2, Christensen 2002)
#   WRF_Chem_K46         — k0 + k2·k3/(k2+k3), T-only rational Arrhenius
#   Photolysis (shared) — host-supplied J channel(s) with scales + min() cap; materializes
#                    one s⁻¹ A-parameter the driver updates (defined in
#                    src/Photolysis.jl, re-exported here)
#   SigmoidBranching — MCM/WRF sigmoid branching pairs
#   TunnelingArrhenius — MCM 1,5-H-shifts: k = A·T^b·exp(−Ea/T)·exp(C/T³) (the
#                    exp(C/T³) quantum-tunneling correction; order-1 CGS s⁻¹)
#
# All Arrhenius bodies except TunnelingArrhenius use the T_ref-normalized
# dimensionless form A·(T/T_ref)^b·exp(−θ/T) with b a PLAIN Float64 (Symbolics
# has no Num^Symbol), the same rounding rationale as ChemMechSim's built-in
# falloff lowering; TunnelingArrhenius keeps MCM's raw T^b (no T_ref). Numeric
# counterparts `wrf_chem_k(...)` are the single-definition formulas for tests and
# RCONST-grid validation against the original Fortran.

module WRF_Chem

using DynamicQuantities: @u_str
import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData, convert_afactor,
                   afactor, ktemp, kvalue, plain

# Shared photolysis core (2026-11-06): the entry point must have included
# src/Photolysis.jl (module PhotolysisCore) into the ENCLOSING scope before
# this file — one copy per session keeps a single Photolysis type identity
# (BoxCore's isa photo_type filter would silently drop rows from a second
# copy).
isdefined(parentmodule(@__MODULE__), :PhotolysisCore) ||
    error("WRF_Chem requires the shared Photolysis module (module PhotolysisCore in src/Photolysis.jl): include \"<runner>/src/Photolysis.jl\" into the enclosing scope BEFORE this file")
import ..PhotolysisCore: Photolysis, photolysis_handler

export WRF_Chem_ArrLimit, WRF_Chem_TroeFc, WRF_Chem_ChemAct, WRF_Chem_Dransfield, WRF_Chem_EP2, WRF_Chem_EP3, WRF_Chem_Peroxy,
       WRF_Chem_Keff, WRF_Chem_Keff2, WRF_Chem_VbsYield, WRF_Chem_Usr9H2O, WRF_Chem_Ho2Ho2H2O, WRF_Chem_K46,
       Photolysis, SigmoidBranching, TunnelingArrhenius, wrf_chem_handlers, wrf_chem_k

# Pr/bcrit floor: solver overshoot can drive a trace species negative, and

# —— module shards (laws/symbolic/parse in definition order; the 2026-11-01——
# stage-b split is semantic since 2026-11-05 — golden suites are the gate)
include("laws.jl")
include("symbolic.jl")
include("parse.jl")

end # module WRF_Chem
