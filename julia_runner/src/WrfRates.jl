# WrfRates.jl — WRF-Chem KPP rate-law family for ChemMechSim, as a STANDALONE
# extension module. Lives in the kpp-cantera-converter_geoschem repository; loads
# into any unmodified ChemMechSim via
#
#     include("WrfRates.jl"); using .WrfRates
#
# No ChemMechSim source file is modified. Three extension mechanisms are used, all
# documented Julia behavior:
#   1. NEW types + NEW generic-function methods (symbolic_rate / needs_T / paramspec /
#      body / wrf photolysis paramspec) — plain open extension.
#   2. rate_type_handlers OVERRIDES for the built-in `three-body` and `falloff` YAML
#      parsers (load_mechanism's documented override contract), adding Cantera
#      `default-efficiency` support used by the converter's catalytic-species
#      three-body workaround.
#   3. One same-signature method replacement: `ChemMechSim._parse_terms` gains `_`
#      in the species-name character class (WRF names like O1D_CB4). Julia replaces
#      the method with a warning; late binding makes the module's own `_parse_equation`
#      call sites pick it up.
#
# Rate families (each matches one Fortran body, verified against the WRF sources):
#   WrfTroeFc      — fixed-Fc Troe/Lindemann falloff: RJPL, RALKE, TROE, TROEE,
#                    TROEMS, TROEEMS, JPL_TROE, FALL, F2, usr23, usr24
#                    (F = Fc^(1/(1+(log10(Pr)/N)²)); a TROEE-type outer Arrhenius
#                    factor is absorbed into BOTH limits — Pr is invariant, exact)
#   WrfChemAct     — Troe + chemical activation (racm_soa_vbs k57 / racm_soa_vbs_het
#                    k63, CO+OH): the activation numerator carries NO [M] — the
#                    Fortran folds it into Pr_act only (kinf_act /[M])
#   WrfDransfield  — TROE2 (Dransfield 1999 OH+NO2, Pr-dependent N)
#   WrfEP2         — additive thermal + Lindemann-saturating term (EP2, RHNO3,
#                    RK_HO_HNO3, usr5)
#   WrfEP3         — additive thermal + [bath]-linear term (EP3, RK_2HO2, RK_2HO2_H2O,
#                    RK_CO_HO, usr8, wrfh2o; bath = total air or a named species)
#   WrfPeroxy      — RO2 cross-reaction matrix row (cbmz peroxy())
#   WrfKeff / WrfKeff2 / WrfVbsYield — NUME/DEN NOx-branching-weighted rates
#   WrfUsr9H2O     — HO2+HO2+H2O with 1/[H2O] factor (usr9; EXTERNAL-ENV input)
#   WrfHo2Ho2H2O   — (RX1+RX2·M)(1+RX3·[H2O]) (RHO2HO2 / usr_HO2_HO2, Christensen 2002)
#   WrfK46         — k0 + k2·k3/(k2+k3), T-only rational Arrhenius
#   WrfPhotolysis  — host-supplied J channel(s) with scales + min() cap; materializes
#                    one s⁻¹ A-parameter the driver updates
#   SigmoidBranching — MCM/WRF sigmoid branching pairs
#   TunnelingArrhenius — MCM 1,5-H-shifts: k = A·T^b·exp(−Ea/T)·exp(C/T³) (the
#                    exp(C/T³) quantum-tunneling correction; order-1 CGS s⁻¹)
#
# All Arrhenius bodies except TunnelingArrhenius use the T_ref-normalized
# dimensionless form A·(T/T_ref)^b·exp(−θ/T) with b a PLAIN Float64 (Symbolics
# has no Num^Symbol), the same rounding rationale as ChemMechSim's built-in
# falloff lowering; TunnelingArrhenius keeps MCM's raw T^b (no T_ref). Numeric
# counterparts `wrf_k(...)` are the single-definition formulas for tests and
# RCONST-grid validation against the original Fortran.

module WrfRates

using DynamicQuantities: @u_str
import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData, convert_afactor,
                   afactor, ktemp, kvalue, plain

export WrfArrLimit, WrfTroeFc, WrfChemAct, WrfDransfield, WrfEP2, WrfEP3, WrfPeroxy,
       WrfKeff, WrfKeff2, WrfVbsYield, WrfUsr9H2O, WrfHo2Ho2H2O, WrfK46,
       WrfPhotolysis, SigmoidBranching, TunnelingArrhenius, wrf_rate_handlers, wrf_k

# Pr/bcrit floor: solver overshoot can drive a trace species negative, and

# —— module shards (2026-11-01 stage-b split; byte-partition of the former ————
# single file — laws/symbolic/parse in definition order; concatenating the
# shards reproduces the pre-split file exactly)
include("wrf/laws.jl")
include("wrf/symbolic.jl")
include("wrf/parse.jl")

end # module WrfRates
