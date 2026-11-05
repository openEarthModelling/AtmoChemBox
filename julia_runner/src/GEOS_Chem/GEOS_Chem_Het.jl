# GEOS_Chem_Het.jl — GEOS-Chem heterogeneous rate families for ChemMechSim,
# as a STANDALONE extension module (the GEOS_Chem_Gas.jl/WRF_Chem.jl pattern:
# no ChemMechSim source file is modified). Lives in the
# kpp-cantera-converter_geoschem repository; loads into any unmodified
# ChemMechSim via
#
#     include("GEOS_Chem_Het.jl"); using .GEOS_Chem_Het
#     mech = load_mechanism("fullchem_het.yaml";
#                           rate_type_handlers = geos_chem_het_handlers())
#
# == Hosted env module (restructure stage ②b, 2026-11-05) ====================
# The env-computation subsystem — HetScenario (the State_Het analog) + the
# SET_SO2 derivation chain (state/ shards) + the scenario machine — lives in
# the submodule GEOS_Chem_State (GEOS_Chem_State.jl), HOSTED here: included
# once at the top of the shard chain below, re-exported through this
# module's export statement, with its non-exported names (underscore
# substrate + module-owned constants + the statechain segments the tests
# reach through this module) bound by explicit `import`.  It may also load
# standalone — but see the hosting contract: GEOS_Chem_State has been
# included by this module, so it must NOT be included again in the same
# session (neither standalone nor re-hosted) — a second include redefines
# the submodule out from under this module's `using`/`import` bindings.
#
# Families: `gc-het-uptake` (62 rows; 14.8.0 P4 adds the 5 SO2uptkby* rows —
# state-second-order educt-limiting kIIR1Ltd, γ refs to scenario fields,
# gate rh>=50) + `gc-het-sulfate-seasalt` (GEOS_Chem_KMT, 6 K_MT rows) +
# `gc-het-halide-uptake` (41 rows, P2 2026-10-31 — same GEOS_Chem_HetUptake struct
# via the state-second-order/tail/branch extensions) + `gc-het-aqueous`
# (GEOS_Chem_KCld, 6 K_CLD rows, P3 2026-10-31 — in-cloud S(IV) chemistry; no γ,
# the RHS keeps the AQCHEM_SO2 product formulas over ~29 shared
# tick-resolved parameters) + `gc-het-so2-mp` (GEOS_Chem_So2MP, 2 HMS rows, P4
# 2026-11-01 — pure KaqHMS/KaqHMS2 scenario-param passthrough) +
# `gc-het-cloud-mdl` (GEOS_Chem_CloudMDL, the K_MDL row, P4 — Cloud_CH2O_MDL's
# closed form: CH2O → methanediol in-cloud condensation).
#
# == Schema contract =========================================================
# The YAML `het-params` section is produced by the converter's hand-authored
# lookup tables (kpp_cantera_converter/parsers/rate_registry/het_uptake.py
# and het_halide.py — those module docstrings are the binding contract).
# Per row:
#
#   mw / mw-species : the uptaking species' MW [g/mol] (srMw = sqrt(mw))
#   terms           : additive rate contributions —
#       {surfaces: [DU1..DU7,SUL,BKC,ORC,SSA,SSC,SLA,IIC,ACL], gamma: <form>,
#        clear?, scale: <field>?, gate: <field>?, kheti: <index>?, branch?}
#           each surface contributes Ars_L1k(xArea(S)·[ClearFr]·[scale],
#           xRadi(S), gamma, srMw) · branch; `kheti` replaces the sum with
#           the direct rate xArea(S)·KHETI_SLA(i) (i = 1..11); ACL = derived
#           acidified fine sea-salt surface (aClArea/aClRadi).  `gate` may
#           name a Bool field or "trop"/"strat" (halide: per-term regime
#           gates).  `branch` (halide): a number, Float64 field, or grammar
#           tree — {"out": name} (the γ template's branch output), {"1-minus":
#           spec}, {"mul": [specs]}, {"br2-yield": {ratio, hi, form}}.
#       {cloud: {gamLiq, gamIce, brLiq, brIce}, gate?}
#           CloudHet entrainment-limited uptake (Holmes et al. 2019); branch
#           ratios are numbers, scenario fields, or the same grammar trees.
#       {n2o5-inorgorg: {geometry: SNA_ORG|SSC, mode: hno3|clno2, y-scale},
#        clear?}
#           McDuffie 2018 reactor: k_tmp·(1−y·Y_ClNO2) [hno3] or k_tmp·y·Y_ClNO2
#           [clno2], k_tmp = Ars_L1k(ClearFr·SA, Rp, gamma, srMw).
#   gates           : "troposphere" (0 if stratBox) | "stratosphere" (0 unless
#                     stratBox) | "rh>=35" (0 unless RELHUM ≥ CRITRH) |
#                     "rh>=50" (0 unless RELHUM ≥ RH_50 — P4, SO2uptkby*)
#   second-order    : educt species name — the Fortran wraps the 1st-order k in
#                     kIIR1Ltd(C(gas), C(educt), k) (HET_MIN_LIFE 1e-3 s floor).
#                     PRESCRIBED educt (option B): stripped from the equation
#                     at freeze time, its concentration read from
#                     HetScenario.educt_conc (row order 1).
#   state-second-order (halide P2 / uptake P4): the educt stays a STATE
#                     reactant (gas species — a real tracer, not a reservoir);
#                     row order 2, RHS = k_{j}_K2·[gas]·[educt] with k_K2 =
#                     kIIR1Ltd refreshed per tick from the STATE educt
#                     concentration.
#   kii-limiting    (P4): "mw-species" (default — the halide convention,
#                     C(mw_species) the limiting arg of the fold) | "educt"
#                     (14.8.0's SO2uptkby* rows INVERT it: RateLawFuncs
#                     :1237/:1262/:1287/:1312 call kIIR1Ltd(C(educt), C(SO2), k)
#                     — educt limiting, SO2 abundant).
#   tail            (halide, P2): "HSO3m"|"SO3mm" — the HOCl SO2 rows multiply
#                     the folded k by the scenario fraction AFTER kIIR1Ltd.
#
# Two 14.8.0 families are FLAT (no het-params block, mirroring gc-het-aqueous):
#   gc-het-so2-mp   : top-level `function` (HMSDecomp|HMSOxidation) + `kparam`
#                     (KaqHMS|KaqHMS2) — the law is pure scenario-param
#                     passthrough (the Fortran bodies read H%KaqHMS/H%KaqHMS2
#                     verbatim); SetHetState's AEROSOL channel derives the
#                     params scenario-side.
#   gc-het-cloud-mdl: `type` only — K_MDL, every coefficient a literal in the
#                     Cloud_CH2O_MDL kernel (SulfurChemFuncs :3793-3857).
#
# Gamma forms ({"const": v} | {"T": [A,b]} | {"T2": [A,b0,b1,b2]} |
# {"Tlin": [a,b]} | {"Tlin-nomax": [a,b]} (no max(·,0) clamp — BrNO3's
# Deiber 2004 form goes negative at strat T and the ars guard zeroes it) |
# {"day-night": [d,n]} | {"rh": [[r0,v0],[r1,v1]]} | {"rh-step": [s,lo,hi]} |
# {"ice-nat": [ice,nat]} | {"ref": field} | {"lin": [a, field]} |
# {"from": "gam-no3"|"gam-o3-br"|"epox"|"gam-clno2"|"gam-clno3a"|
#  "gam-clno3i"|"gam-hobr-a"|"gam-hobr-c"|"gam-hobr-i"|"gam-hocl-c"|
#  "gam-hocl-a", ph/hp?, cl?, br?}).
#
# == The kernel taxonomy =====================================================
# Everything above reduces to five physics kernel groups plus one schema
# flag (decision 2026-10-30, halide templates added 2026-10-31; Fortran
# ground truth in parentheses):
#   1. ars_l1k       — Jacob 2000 resistor model     (rateLawUtilFuncs :77)
#   2. cloud_het     — entrainment-limited uptake     (rateLawUtilFuncs :142)
#   3. reactive gamma — gam_no3 / gam_o3_br / gam_epox
#                      (fullchem_RateLawFuncs :2982 / :3198 / :3305)
#   4. n2o5_inorgorg — Bertram&Thornton 2009 + McDuffie 2018 coating reactor
#                      (fullchem_RateLawFuncs :2697 + ClNO2_BT :2852)
#   5. Schwartz-γ halide templates — gam_clno2 / gam_clno3_aer / gam_clno3_ice
#      / gam_hobr_aer / gam_hobr_cld / gam_hobr_ice / gam_hocl_cld /
#      gam_hocl_aer (fullchem_RateLawFuncs :868-2542) + Br2_Yield (:1490):
#      the same 1/(1/α + 1/gb) resistor with reactive liquid-phase k terms;
#      several return BRANCH OUTPUTS (halide/S(IV) shares of k_tot) that the
#      branch grammar multiplies into the row.
# plus kIIR1Ltd (rateLawUtilFuncs :98) as the `second-order` /
# `state-second-order` schema flag.
#
# == Units / lowering ========================================================
# All evaluation is CGS exactly as the Fortran (cm, molec, s; areas cm²/cm³,
# radii cm, T K, NUMDEN molec/cm³): geos_chem_het_k returns s⁻¹ for order-1 and
# prescribed rows (option B: the kIIR1Ltd fold returns the effective
# first-order rate with the prescribed educt concentration already folded
# in — see HetScenario.educt_conc); state-second-order rows return the
# SECOND-order row constant kII [cm³/molec/s] (their RHS is kII·[gas]·[educt]
# with both reactants in the equation, tail folded).  Direction A step 2
# lowers the law through its own ChemMechSim.symbolic_rate extension (the
# six gc-* gas-law seam, GEOS_Chem_Gas.jl): the ars_l1k resistor lives IN the
# RHS over named default-0 scenario parameters (het_xArea_S, het_NUMDEN, …)
# that the law's refresh layer (geos_chem_het_layer) writes on a dt grid.  All
# parameters default 0 — a layerless box is structurally zero-perturbation
# (γ=0 → area/Inf = 0, the float semantics of the Fortran γ<1e-30 guard).
#
# == Constants provenance ====================================================
# RSTARG/RGASLATM/AVO are GEOS-Chem PhysConstants values (the T-derived
# FOUR_R_T / EIGHT_RSTARG_T / FOUR_RGASLATM_T commonIncludeVars are assigned
# in the KPP-generated Update_RCONST, absent from this checkout).  FOUR_R_T
# multiplies Henry constants in M/bar, so it uses R in L·bar/(mol·K) =
# RSTARG/100; FOUR_RGASLATM_T pairs with HSTAR in mol/m³/atm (RGASLATM in
# L·atm/(mol·K) + the 1e-3 L→m³ fold in the Fortran).
#
# Tests: julia_runner/test_geos_het_rates.jl — every function recomputed at sampled
# environmental states against independent Julia transcriptions of the
# Fortran bodies (27 uptake functions at 4 states; the 33 halide functions
# at 7 states, including the kernel-γ functions the Python suite defers
# here); plus the decomposition invariant and the full-freeze census.

module GEOS_Chem_Het

import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData
using DynamicQuantities: @u_str
using ModelingToolkit: getname, unknowns, setp
using SciMLBase: DiscreteCallback

# —— hosted env module (restructure stage ②b, 2026-11-05) ——————————————————
# GEOS_Chem_State (state/ shards: HetScenario + the SET_SO2 chain + the
# scenario machine) is hosted FIRST — every het shard below consumes it.
include(joinpath(@__DIR__, "GEOS_Chem_State.jl"))
using .GEOS_Chem_State

# Everything off GEOS_Chem_State's export list that the law shards below or
# the module-qualified downstream surface need (drivers/tests:
# `GEOS_Chem_Het.ODE_X`, `const T0 = GEOS_Chem_Het.T0`,
# `using .GEOS_Chem_Het: kCO21, …`) is bound by explicit import — underscore
# names are never exported.
import .GEOS_Chem_State: ODE_X, KPP_STATEHET_COLS, KPP_TIMELINE_HEADER,
    T0, P0, C_AIR, PPB,
    ACL_IDX, _SURF_IDX,
    AVO, CON_ATM_BAR, CRITRH, HET_MIN_LIFE, HET_MIN_RATE, INV_T298,
    RGASLATM, RH_50, RSTARG, R_LBAR,
    _is_safe_div, _reactodiff_corr, _safe_div, _surface,
    _kcl_chain, _set_so2_open,
    statechain_met, statechain_ions, statechain_metals, get_hplus,
    statechain_halides, statechain_cld, statechain_siv,
    statechain_so2_gammas,
    kCO21, kCO22, kSO21, kSO22, kHNO3, kNH3, kHCl, kFA, kAA,
    dkCO21, dkCO22, dkSO21, dkSO22, dkHNO3, dkNH3, dkHCl, dkFA, dkAA,
    CaCO3_precip, _l2g_halide, _ssa_conc

# (HetScenario, HET_SURFACES, with_overrides, statechain and the scenario
# machine are re-exported below from GEOS_Chem_State via `using` above.)
export GEOS_Chem_HetUptake, GEOS_Chem_KMT, GEOS_Chem_KCld, GEOS_Chem_So2MP, GEOS_Chem_CloudMDL, HetScenario,
       GammaSpec, geos_chem_het_handlers,
       geos_chem_het_k, HET_SURFACES, ars_l1k, cloud_het, gam_no3, gam_o3_br,
       gam_epox, n2o5_inorgorg, kiir1_ltd,
       gam_clno2, gam_clno3_aer, gam_clno3_ice, gam_hobr_aer, gam_hobr_cld,
       gam_hobr_ice, gam_hocl_cld, gam_hocl_aer, br2_yield,
       geos_chem_het_c_species, geos_chem_het_layer, with_overrides, statechain,
       prescribed_scenario, so2mp_scenario, scenario_fun, relhum_t,
       state_scenario, deplete_scenario

# —— module shards (semantic split; the state chain moved out to the hosted
# GEOS_Chem_State submodule in stage ②b; the 2026-11-01 stage-b concatenation
# constraint is retired 2026-11-05 — the shards are semantic families, and
# the golden suites are the gate)
include("het/kernels.jl")    # kernel groups 1-4: ars_l1k, kiir1_ltd, cloud_het,
                             # reactive γ (gam_no3/gam_o3_br/gam_epox), n2o5
include("het/gammas.jl")     # kernel group 5: the 8 Schwartz-γ templates
include("het/terms.jl")      # GammaSpec/eval_gamma, branch grammar, term structs
include("het/uptake.jl")     # GEOS_Chem_HetUptake law + symbolic_rate + row plans
include("het/kmt.jl")        # GEOS_Chem_KMT (gc-het-sulfate-seasalt)
include("het/kcld.jl")       # GEOS_Chem_KCld (gc-het-aqueous) + _gate_on
include("het/so2mp.jl")      # GEOS_Chem_So2MP + GEOS_Chem_CloudMDL (P4, 14.8.0)
include("het/parse.jl")      # het-params YAML parsing + geos_chem_het_handlers
include("het/layer.jl")      # geos_chem_het_c_species + the refresh layer + the KPP
                             # timeline exporter (kpp_dump_row!, ②a)

end # module GEOS_Chem_Het
