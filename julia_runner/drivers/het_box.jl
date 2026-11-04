# GEOS-Chem fullchem HETEROGENEOUS-uptake box driver (self-contained; lives in
# the kpp-cantera-converter_geoschem repository).
#
#   julia --project=<ChemMechSim> julia_runner/drivers/het_box.jl <mech-name> [days] [solver] [frozen|diurnal] [zero|het|so2mp|state|deplete]
#          [--export-scenario <dir>]   (KPP reference-box export, Phase-1
#                                       Task 3 — see the export block below)
#
# <mech-name> selects mechanisms/<name>.yaml — the het freeze
# (geoschem_fullchem_het: gas 965 + 62 gc-het-uptake + 6 K_MT
# gc-het-sulfate-seasalt + 41 gc-het-halide-uptake + 6 gc-het-aqueous
# K_CLD rows, scripts/geoschem_het_freeze.py).  Photolysis identical to
# wrf_box.jl (TUV-x hosted); the difference is the het layer: the
# mechanism's 115 het rows lower through the law's symbolic_rate
# extension (ars_l1k resistor in the RHS over named default-0 scenario
# parameters, option-B second-order folds included — prescribed educts on
# the 36 aerosol rows, STATE educts kept in the equations on the 15 halide
# gas rows; the K_MT rows resolve
# an effective γ per tick with the kIIR1Ltd lifetime floors as the γ cap,
# div-o3 rows folding 1/[O3]; the K_CLD rows keep the six AQCHEM_SO2
# product formulas in the RHS over ~29 shared tick-resolved chain params —
# no γ, no resistor, the SET_SO2 entry gate resolves the chain to nothing
# off-cloud) refreshed on a 60 s grid by the law module's
# own layer (GeosHetRates.geos_het_layer) — this driver only builds the
# layer and hands it to BoxCore.
#
# Scenario modes (last CLI arg):
#   zero — NO scenario passed: het parameters keep their default 0 and the box
#          is dynamically identical to the gas-only freeze (the documented
#          zero-perturbation regression mode; species set is the same 357;
#          SO2 stays unseeded — the S(IV) chain stays dormant).
#   het  — the prescribed HetScenario below (Gap-2 wiring, step 3 adds time
#          interpolation): mid-latitude polluted urban aerosol/cloud state,
#          every field a documented literal, nothing diagnosed from the box
#          state (Gap 3 will source aerosol water/pH/halides).  Diurnal runs
#          interpolate SUNCOS from the TUV-x solar sidecar (the sun of the
#          photolysis table itself) and RELHUM on a diurnal shape crossing
#          CRITRH=35 — the 26 rh>=35-gated rows shut off on dry afternoons;
#          frozen runs hold the constant scenario with the frozen SUNCOS.
#          het mode ALSO seeds SO2 (0.4 ppb) into X_INIT — the gas freeze's
#          X_INIT carries no SO2, and without it the 6 K_CLD rows gate off
#          at the SO2 v/v floor and the S(IV) chain never activates (zero
#          mode stays unseeded so the ZP comparison is exact).
#   state — Gap 3 (2026-11-03): the prescribed base plus QL = 1e-6
#          kg/kg grid liquid water, but the scenario is the 2-arg
#          statechain seam (t, c) -> statechain(base_at(t), c) — the
#          SET_SO2 state-derivation chain (in-cloud LWC, cloud pH through
#          the GET_HPLUS Newton, Mn/Fe metals, KaqHMS/KaqHMS2) derives
#          from the LIVE box state per 60 s refresh tick instead of
#          scenario literals.  SUNCOS/RELHUM keep the per-mode behavior
#          (diurnal interpolation / frozen constant); the base's
#          LWC/phCloud/MnII/FeIII literals survive only as the SET_SO2
#          gate-OFF fallbacks (phCloud gate-off is the SCF:1006
#          entry-zeroed 0.0, MnII/FeIII the Fortran's previous-tick
#          persistence; ⑤/⑤b/⑥ override the halide+cloud families AND
#          the five SO2uptkBy* γ's in both branches — fix ② 2026-11-04,
#          statechain_so2_gammas, replacing the so2mp gamma literals).
#   deplete — the knife-edge experiment (2026-11-03): everything state
#          mode does, PLUS the 6 option-B aerosol-educt reservoirs
#          (SALAAL/SALCAL/SALACL/SALCCL/BrSALA/BrSALC) become FINITE.
#          Today both boxes run them as an infinite-fuel boundary
#          condition (KPP re-pins every tick; Julia prescribes constant
#          educt_conc) and the autocatalytic Br activation amplifies the
#          ~1e-4 implementation noise into basin selection (day-2+ O3
#          divergence).  Here they are SEEDED into the state at the pin
#          values: production stays native (the post-strip rows keep
#          them as products), consumption — stripped from the equations
#          at freeze (option B) — returns as an explicit-Euler decrement
#          on the layer's own 60 s grid, and the scenario's educt_conc
#          reads the LIVE state values (the same c the N2O5 reactor
#          reads).  KPP side: kpp_box_driver mode `hetd` (pin at t=0
#          only; its ODE carries the original reactant stoich incl. the
#          K_MT(1/4) `- SALAAL`/`- SALCAL` double rows — mirrored by the
#          ν=2 decrement there).  One documented residual asymmetry:
#          KPP's SetStateHet derives its f_Alk/acid flags from the LIVE
#          SALAAL/SALCAL; Julia keeps the base literals (Gap-3 wiring
#          does not derive those from state).
#          Fix ④ (2026-11-04): point the driver at the UNSTRIPPED variant
#          (geoschem_fullchem_het_1480_unstripped, freeze --keep-educts) and
#          the deplete experiment runs WITHOUT the Euler bookkeeping — all
#          61 second-order rows keep their educt as a state reactant (the
#          36 uptake/halide strips + the 6 K_MT rows; K_MT(1)/(4) order 3
#          with the `- SALAAL`/`- SALCAL` alkalinity-return tokens netting
#          ν=2 in the ODE itself), the RHS consumes the reservoirs
#          natively, and the solve carries a positivity guard scoped to the
#          6 reservoirs (stiff fuel-out at cE→1⁺; SO2 legitimately ends
#          negative — K_CLD's ÷[SO2] compensation rows — so the guard must
#          stay scoped).  This is the shape that matches the KPP ODE
#          one-to-one: same equations, same state, no re-pinning.
#
# ChemMechSim itself is unmodified: GeosRates.jl (gas, hosts WrfRates — never
# include both) + GeosHetRates.jl (het kernels/handler) are standalone
# extension modules merged at the handler-table level.

using ChemMechSim
using ModelingToolkit
using ModelingToolkit: getname
using OrdinaryDiffEq
using SciMLBase
using Printf
using YAML

# —— scenario constants (same physical setup as wrf_box.jl) ————————————————
const T0    = 298.0        # K
const P0    = 101325.0     # Pa
const R_GAS = 8.31446      # J/(mol·K)
const C_AIR = P0 / (R_GAS * T0)   # total air [mol/m³] ≈ 40.9
const PPB   = 1.0e-9

# the 6 option-B aerosol-educt reservoirs (deplete mode): seeded into the
# state at the pin values (prescribed_scenario().educt_conc), production
# native, consumption per-tick Euler — see the header's deplete paragraph.
# Fix ④ (2026-11-04): on the UNSTRIPPED variant
# (geoschem_fullchem_het_1480_unstripped) the same 6 names are STATE
# REACTANTS — the RHS consumes them natively (no Euler wrap) and this tuple
# instead scopes the solve's positivity guard (the stiff fuel-out transition
# at cE→1⁺ would otherwise step slightly past zero; SO2 stays OUT of the
# guard — it legitimately ends negative in the deplete scenario)
const DEPLETE_RESERVOIRS = ("SALAAL", "SALCAL", "SALACL", "SALCCL",
                            "BrSALA", "BrSALC")

include(joinpath(@__DIR__, "..", "src", "GeosRates.jl"))
using .GeosRates
include(joinpath(@__DIR__, "..", "src", "GeosHetRates.jl"))
using .GeosHetRates
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
using .BoxCore

# het rate handlers: gas superset (gc-* + wrf-photolysis) + the two het laws
het_box_handlers() = merge(geos_rate_handlers(), geos_het_handlers())

"""Prescribed mid-latitude polluted-aerosol scenario (Gap-2 first wiring).
Every field is a documented literal (defaults left at the HetScenario
doc-values where reasonable): mid-latitude polluted urban aerosol load,
daytime, mostly cloud-free.  RELHUM/SUNCOS here are the t=0 anchors of the
time-interpolated closure below.  P2 (2026-10-31) adds the halide
composition proxies the 41 gc-het-halide-uptake rows read (deliquesced
sea-salt halide molalities, Br/Cl ratios, cloud/film fractions, ice
thetas); P3 (2026-10-31) adds the AQCHEM_SO2 inputs (in-cloud LWC,
pressure, transition-metal molalities — cloud fraction reuses CldFr).
★ ⑤b (2026-11-03) flips the `ph*` fields to pH VALUES (the Fortran
State_Chm members' semantics — kcld converts to H⁺, Gam_ClNO2 gates on
the raw value); Gap 3's statechain derives these and the remaining
composition proxies from the box state."""
function prescribed_scenario()
    return HetScenario(;
        T = T0,
        NUMDEN = C_AIR * 6.022140857e23 / 1.0e6,   # molec/cm³
        RELHUM = 60.0,
        SUNCOS = 0.5,
        stratBox = false,
        natSurface = false,
        # mostly cloud-free (cloud terms contribute ~0 through CldFr=0.05)
        CldFr = 0.05, ClearFr = 0.95,
        # polluted urban aerosol: sulfate/OC surface prominent
        xArea = [1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7,
                 2.0e-7, 1.0e-7, 5.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7],
        xRadi = fill(0.8e-5, 14),
        aClArea = 1.0e-7, aClRadi = 1.0e-4, aClVol = 2.0e-11,
        AWATER_FINE = 10.0, AWATER_COARSE = 2.0,   # µg/m³
        # 11-entry SLA lookup (P2 widened 6 → 11; halide rows read 3-5, 7-11)
        KHETI_SLA = [1.0e-4, 5.0e-5, 4.0e-4, 2.0e-4, 6.0e-4, 3.0e-5,
                     7.0e-5, 8.0e-5, 9.0e-5, 1.05e-4, 1.1e-4],
        f_Acid_SSA = 0.5, f_Acid_SSC = 0.5,
        H_PLUS = 1.0e-4,                            # mol/L, pH≈4
        SO4_molal = 1.0e-3, NO3_molal = 1.0e-3, HSO4_molal = 1.0e-4,
        # —— P2 halide composition (deliquesced sea salt / cloud droplet) ————
        Cl_conc_SSA = 5.5, Cl_conc_SSC = 5.5,       # mol/L (seawater Cl⁻)
        Cl_conc_Cld = 2.0e-3,
        Br_conc_SSA = 0.02, Br_conc_SSC = 0.01,     # mol/L (enriched Br⁻)
        Br_conc_Cld = 8.0e-4,
        # pH VALUES (⑤b semantics): phCloud 4.0 keeps H⁺ = 1e-4 mol/L for
        # the frozen K_CLD chain (10^(-4.0)); phSSA 0 = the box's unfilled
        # AteAeropH artifact (Gam_ClNO2 surface Cl path open either way —
        # ph only gates, 2e-4-as-pH and 0 both sit below the cutoff)
        phCloud = 4.0, phSSA1 = 0.0, phSSA2 = 0.0,
        H_conc_lCl = 5.0e-5, H_conc_SSA = 2.0e-4, H_conc_SSC = 1.0e-3,
        HSO3_aq = 3.0e-6, SO3_aq = 5.0e-8, TSO3_aq = 1.0e-5,  # mol/L S(IV)
        HSO3m = 0.7, SO3mm = 0.2,                   # aerosol S(IV) fractions
        Br_over_Cl_Cld = 2.0e-3, Br_over_Cl_SSA = 4.0e-4,
        Br_over_Cl_SSC = 2.0e-3,
        frac_Cl_CldA = 0.35, frac_Cl_CldC = 0.25, frac_Cl_CldG = 0.40,
        frac_Br_CldA = 0.45, frac_Br_CldC = 0.30, frac_Br_CldG = 0.25,
        frac_SALACL = 0.6, frac_HSO3_aq = 0.8, frac_SO3_aq = 0.3,
        HCl_theta = 0.9, HBr_theta = 0.05, HNO3_theta = 0.4,
        # prescribed option-B educts (molec/cm³): halide/alkalinity reservoirs
        # external to the gas ODE.  Sea-salt alkalinity (SALAAL/SALCAL, the
        # K_MT educts) at marine-boundary-layer levels turns the 6 K_MT rows
        # on; the uptake defaults carry the halide keys.  The 15 halide
        # GAS-educt rows (H2O/HCl/HBr/SO2) do NOT read educt_conc — their
        # educt is a state reactant.
        educt_conc = Dict(
            "H2O"    => 2.95e17,   # ≈ 1.2 % mixing ratio (the H2O X_INIT)
            "SALACL" => 4.0e8, "SALCCL" => 4.0e8,
            "HCl"    => 2.5e9, "HBr" => 2.5e7,
            "BrSALA" => 1.0e7, "BrSALC" => 1.0e7,
            "SALAAL" => 4.0e8, "SALCAL" => 1.0e9,
        ),
        # —— P3 aqueous inputs (the AQCHEM_SO2 / K_CLD scenario) ————————————
        # lightly-cloudy polluted box: 5 % cloud fraction carrying 0.3 g/m³
        # IN-CLOUD liquid water (grid LWC ≈ 0.015 g/m³), trace transition
        # metals.  CldFr 0.05 > 1e-4 opens the SET_SO2 entry gate (the
        # phCloud > 0 conjunct = the SCF:1006 gate-off marker, satisfied by
        # the base literal 4.0 above); SO2 comes from the het-mode X_INIT
        # seeding.
        LWC = 3.0e-7,               # m³ H₂O/m³ air (in-cloud)
        P_atm = 1.0,
        MnII = 1.0e-6, FeIII = 5.0e-6,   # mol/L
    )
end

"""Diurnal RELHUM shape [%, t in s]: mean 60, amplitude 30 — pre-dawn max
at 04:00, mid-afternoon min at 16:00, range 30–90 (dry polluted-urban
afternoon).  Crossing CRITRH=35 for ~2.4 h around the min shuts the 26
rh>=35-gated rows off; the rh-step γ row flips at 50% (morning/evening)."""
relhum_t(t) = clamp(60.0 + 30.0 * cos(2π * (t - 4.0 * 3600.0) / 86400.0), 5.0, 100.0)

# (with_overrides is module-owned since Gap 3 Task 4 — GeosHetRates exports
# it; the driver's former local definition shadowed the export and was
# deleted in Task 5, identical body.)

"""Time-interpolated het scenario (Gap 2 step 3): the constant base with
SUNCOS from the TUV-x solar sidecar (the same geometry and node grid that
drive the photolysis table — `load_solar`'s closure interpolates exactly
like the diurnal J callback) and RELHUM from `relhum_t`.  Everything else
stays constant: T and NUMDEN track the box's fixed-T/fixed-P kinetic
convention; cloud fractions and aerosol state are Gap 3."""
scenario_fun(base::HetScenario, suncos) =
    t -> with_overrides(base; SUNCOS = suncos(t), RELHUM = relhum_t(t))

"""SO2-multiphase-activated variant of the prescribed scenario (the
14.8.0-vs-14.5.0 comparison).  The 5 SO2uptkBy* uptake rows and the two
flat gc-het-so2-mp laws read the P4 scenario fields (gamma_SO2_*,
KaqHMS, KaqHMS2), which default 0 — the new chemistry is structurally
zero without aerosol state.  This variant activates it at documented
values:

* KaqHMS  = KHMS*(Kw1/Hplus_a)  (SetHetState :724, closed form) at the
  scenario state — T = T0 = 298 K (both exp factors are 1), Hplus_a =
  H_PLUS = 1e-4 mol/L (pH 4):   3.6e3 * 1e-14/1e-4 = 3.6e-7   [1/s]
* KaqHMS2 = KHMS2*dOH with dOH = 10^(pH-14)/AIRNUMDEN (:731; RHO_num is
  the air number density ≈ 2.46e19):   2.65e8 * 1e-10/2.46e19
  = 1.08e-21  [cm³/molec/s]
* gamma_SO2_* are REPRESENTATIVE mid-range literals (TMI 1e-4, H2O2 and
  O3 5e-5, NO2 1e-6, CH2O 1e-5): the Fortran derives each from full
  aerosol state through reactive-diffusion resistor models (SetHetState
  :560-660 — Henry partitioning, ionic-strength corrections, S(IV)
  speciation, Fuchs-style ReactoDiff_Corr), Gap-3 machinery not
  transcribed here; the literals span the aqueous-aerosol range of the
  HMS/S(IV) modelling literature.

Everything else is the unmodified prescribed_scenario() — RELHUM still
rides the diurnal 30-90 % shape (crossing the rh>=50 gate of the 5
SO2uptkBy* rows twice daily), SUL+ORC surfaces still come from xArea."""
function so2mp_scenario()
    return with_overrides(prescribed_scenario();
        gamma_SO2_TMI = 1.0e-4, gamma_SO2_H2O2 = 5.0e-5,
        gamma_SO2_O3 = 5.0e-5, gamma_SO2_NO2 = 1.0e-6,
        gamma_SO2_CH2O = 1.0e-5,
        KaqHMS = 3.6e-7, KaqHMS2 = 1.08e-21)
end

# ═════════════════════════════════════════════════════════════════════════════
# KPP reference-box export (Phase-1 Task 3, kpp-cantera-converter_geoschem
# kpp_reference_box/) — everything below this bar exists ONLY for the
# --export-scenario mode; without the flag the driver behaves exactly as
# before (same scenario, same solve, same outputs).
#
# The Fortran KPP box (Task 4/5) cannot compute the time-varying scenario
# itself, so the reference driver exports it on the SAME 60 s grid the het
# layer refreshes on (semantic parity by construction: the Fortran box only
# ever consumes tables this export produces):
#
#   timeline.csv   t_s,suncos,relhum,temp,numden,h2o, <State_Het inputs>,
#                  k_cld_1..6,k_mdl — 5761 rows (0:60:345600 s; explicit
#                  t=0 dump, mirroring the layer's explicit t=0 parameter
#                  pass, then one row per refresh tick).  State_Het columns
#                  are Fortran field names in HetState declaration order
#                  (commonIncludeVars.H), arrays flattened name_i; the set
#                  is the fields the eqn-called het functions actually READ
#                  (derived by tests/test_kpp_phase1_export.py from the
#                  origin Fortran).  NOT exported: TurnOffHetRates (the
#                  driver hard-sets .false.) and the constants PI/AVO (set
#                  once at init).  k_cld/k_mdl = GeosHetRates.geos_het_k at
#                  scenario(t) and the live solution state — the PURE-CGS
#                  Fortran-reference evaluator (NOT symbolic_rate, which
#                  applies the ODE unit fold; the Fortran K_CLD/K_MDL
#                  module arrays consume CGS k) — because the K_CLD/K_MDL
#                  fills live inside the unbuildable SET_SO2 (recorded
#                  design deviation: these families validate solver+unit+
#                  scenario consistency, their transcription is backed by
#                  the Julia recompute suite).
#   ic_het.csv     species,value_molec_cm3 (YAML names) — u0 AFTER the SO2
#                  0.4 ppb het-mode seed; the gas IC is the same table with
#                  SO2 zeroed (parse_gckpp.join_ic).
#   educt_pin.csv  the scenario's prescribed option-B educt constants.
# ═════════════════════════════════════════════════════════════════════════════

"""(timeline column, HetScenario field, array index | 0) — the State_Het
mapping table (design-decision 7): rename rules aWater(2) ↔
AWATER_FINE/AWATER_COARSE and pHSSA(2) ↔ phSSA1/phSSA2, shape rules the
flattened KHETI_SLA(11)/xArea(14)/xRadi(14)/xH2O(14)/xVol(14)."""
const KPP_STATEHET_COLS = (
    ("natSurface", :natSurface, 0),
    ("stratBox", :stratBox, 0),
    ("aClArea", :aClArea, 0),
    ("aClRadi", :aClRadi, 0),
    ("aClVol", :aClVol, 0),
    ("aIce", :aIce, 0),
    ("aLiq", :aLiq, 0),
    ("aWater_1", :AWATER_FINE, 0),
    ("aWater_2", :AWATER_COARSE, 0),
    ("Br_conc_Cld", :Br_conc_Cld, 0),
    ("Br_conc_SSA", :Br_conc_SSA, 0),
    ("Br_conc_SSC", :Br_conc_SSC, 0),
    ("Br_over_Cl_Cld", :Br_over_Cl_Cld, 0),
    ("Br_over_Cl_SSA", :Br_over_Cl_SSA, 0),
    ("Br_over_Cl_SSC", :Br_over_Cl_SSC, 0),
    ("Cl_conc_Cld", :Cl_conc_Cld, 0),
    ("Cl_conc_SSA", :Cl_conc_SSA, 0),
    ("Cl_conc_SSC", :Cl_conc_SSC, 0),
    ("cldFr", :CldFr, 0),
    ("clearFr", :ClearFr, 0),
    ("frac_Br_CldA", :frac_Br_CldA, 0),
    ("frac_Br_CldC", :frac_Br_CldC, 0),
    ("frac_Br_CldG", :frac_Br_CldG, 0),
    ("frac_Cl_CldA", :frac_Cl_CldA, 0),
    ("frac_Cl_CldC", :frac_Cl_CldC, 0),
    ("frac_Cl_CldG", :frac_Cl_CldG, 0),
    ("frac_HSO3_aq", :frac_HSO3_aq, 0),
    ("frac_SALACL", :frac_SALACL, 0),
    ("frac_SO3_aq", :frac_SO3_aq, 0),
    ("gamma_HO2", :gamma_HO2, 0),
    ("gamma_SO2_TMI", :gamma_SO2_TMI, 0),
    ("gamma_SO2_H2O2", :gamma_SO2_H2O2, 0),
    ("gamma_SO2_O3", :gamma_SO2_O3, 0),
    ("gamma_SO2_NO2", :gamma_SO2_NO2, 0),
    ("gamma_SO2_CH2O", :gamma_SO2_CH2O, 0),
    ("KaqHMS", :KaqHMS, 0),
    ("KaqHMS2", :KaqHMS2, 0),
    ("HBr_theta", :HBr_theta, 0),
    ("HCl_theta", :HCl_theta, 0),
    ("H_conc_LCl", :H_conc_lCl, 0),
    ("H_conc_SSA", :H_conc_SSA, 0),
    ("H_conc_SSC", :H_conc_SSC, 0),
    ("HNO3_theta", :HNO3_theta, 0),
    ("HSO3_aq", :HSO3_aq, 0),
    ("SO3_aq", :SO3_aq, 0),
    ("HSO3m", :HSO3m, 0),
    ("SO3mm", :SO3mm, 0),
    ("TSO3_aq", :TSO3_aq, 0),
    ("H_plus", :H_PLUS, 0),
    ("KHETI_SLA_1", :KHETI_SLA, 1),
    ("KHETI_SLA_2", :KHETI_SLA, 2),
    ("KHETI_SLA_3", :KHETI_SLA, 3),
    ("KHETI_SLA_4", :KHETI_SLA, 4),
    ("KHETI_SLA_5", :KHETI_SLA, 5),
    ("KHETI_SLA_6", :KHETI_SLA, 6),
    ("KHETI_SLA_7", :KHETI_SLA, 7),
    ("KHETI_SLA_8", :KHETI_SLA, 8),
    ("KHETI_SLA_9", :KHETI_SLA, 9),
    ("KHETI_SLA_10", :KHETI_SLA, 10),
    ("KHETI_SLA_11", :KHETI_SLA, 11),
    ("HSO4_molal", :HSO4_molal, 0),
    ("NO3_molal", :NO3_molal, 0),
    ("SO4_molal", :SO4_molal, 0),
    ("pHCloud", :phCloud, 0),
    ("pHSSA_1", :phSSA1, 0),
    ("pHSSA_2", :phSSA2, 0),
    ("OMOC_POA", :OMOC_POA, 0),
    ("OMOC_OPOA", :OMOC_OPOA, 0),
    ("rIce", :rIce, 0),
    ("rLiq", :rLiq, 0),
    ("f_Acid_SSA", :f_Acid_SSA, 0),
    ("f_Acid_SSC", :f_Acid_SSC, 0),
    ("f_Alk_SSA", :f_Alk_SSA, 0),
    ("f_Alk_SSC", :f_Alk_SSC, 0),
    ("SSA_is_Alk", :SSA_is_Alk, 0),
    ("SSA_is_Acid", :SSA_is_Acid, 0),
    ("SSC_is_Alk", :SSC_is_Alk, 0),
    ("SSC_is_Acid", :SSC_is_Acid, 0),
    ("xArea_1", :xArea, 1),
    ("xArea_2", :xArea, 2),
    ("xArea_3", :xArea, 3),
    ("xArea_4", :xArea, 4),
    ("xArea_5", :xArea, 5),
    ("xArea_6", :xArea, 6),
    ("xArea_7", :xArea, 7),
    ("xArea_8", :xArea, 8),
    ("xArea_9", :xArea, 9),
    ("xArea_10", :xArea, 10),
    ("xArea_11", :xArea, 11),
    ("xArea_12", :xArea, 12),
    ("xArea_13", :xArea, 13),
    ("xArea_14", :xArea, 14),
    ("xH2O_1", :xH2O, 1),
    ("xH2O_2", :xH2O, 2),
    ("xH2O_3", :xH2O, 3),
    ("xH2O_4", :xH2O, 4),
    ("xH2O_5", :xH2O, 5),
    ("xH2O_6", :xH2O, 6),
    ("xH2O_7", :xH2O, 7),
    ("xH2O_8", :xH2O, 8),
    ("xH2O_9", :xH2O, 9),
    ("xH2O_10", :xH2O, 10),
    ("xH2O_11", :xH2O, 11),
    ("xH2O_12", :xH2O, 12),
    ("xH2O_13", :xH2O, 13),
    ("xH2O_14", :xH2O, 14),
    ("xRadi_1", :xRadi, 1),
    ("xRadi_2", :xRadi, 2),
    ("xRadi_3", :xRadi, 3),
    ("xRadi_4", :xRadi, 4),
    ("xRadi_5", :xRadi, 5),
    ("xRadi_6", :xRadi, 6),
    ("xRadi_7", :xRadi, 7),
    ("xRadi_8", :xRadi, 8),
    ("xRadi_9", :xRadi, 9),
    ("xRadi_10", :xRadi, 10),
    ("xRadi_11", :xRadi, 11),
    ("xRadi_12", :xRadi, 12),
    ("xRadi_13", :xRadi, 13),
    ("xRadi_14", :xRadi, 14),
    ("xVol_1", :xVol, 1),
    ("xVol_2", :xVol, 2),
    ("xVol_3", :xVol, 3),
    ("xVol_4", :xVol, 4),
    ("xVol_5", :xVol, 5),
    ("xVol_6", :xVol, 6),
    ("xVol_7", :xVol, 7),
    ("xVol_8", :xVol, 8),
    ("xVol_9", :xVol, 9),
    ("xVol_10", :xVol, 10),
    ("xVol_11", :xVol, 11),
    ("xVol_12", :xVol, 12),
    ("xVol_13", :xVol, 13),
    ("xVol_14", :xVol, 14),
)

"""Single-source timeline header (tests/test_kpp_phase1_export.py extracts
this literal; the Fortran driver's EXPECTED_TIMELINE_HEADER must be
byte-equal).  Column order == the dump order — kpp_export_wiring asserts the
literal and the table agree at every export run."""
const KPP_TIMELINE_HEADER = "t_s,suncos,relhum,temp,numden,h2o,natSurface,stratBox,aClArea,aClRadi,aClVol,aIce,aLiq,aWater_1,aWater_2,Br_conc_Cld,Br_conc_SSA,Br_conc_SSC,Br_over_Cl_Cld,Br_over_Cl_SSA,Br_over_Cl_SSC,Cl_conc_Cld,Cl_conc_SSA,Cl_conc_SSC,cldFr,clearFr,frac_Br_CldA,frac_Br_CldC,frac_Br_CldG,frac_Cl_CldA,frac_Cl_CldC,frac_Cl_CldG,frac_HSO3_aq,frac_SALACL,frac_SO3_aq,gamma_HO2,gamma_SO2_TMI,gamma_SO2_H2O2,gamma_SO2_O3,gamma_SO2_NO2,gamma_SO2_CH2O,KaqHMS,KaqHMS2,HBr_theta,HCl_theta,H_conc_LCl,H_conc_SSA,H_conc_SSC,HNO3_theta,HSO3_aq,SO3_aq,HSO3m,SO3mm,TSO3_aq,H_plus,KHETI_SLA_1,KHETI_SLA_2,KHETI_SLA_3,KHETI_SLA_4,KHETI_SLA_5,KHETI_SLA_6,KHETI_SLA_7,KHETI_SLA_8,KHETI_SLA_9,KHETI_SLA_10,KHETI_SLA_11,HSO4_molal,NO3_molal,SO4_molal,pHCloud,pHSSA_1,pHSSA_2,OMOC_POA,OMOC_OPOA,rIce,rLiq,f_Acid_SSA,f_Acid_SSC,f_Alk_SSA,f_Alk_SSC,SSA_is_Alk,SSA_is_Acid,SSC_is_Alk,SSC_is_Acid,xArea_1,xArea_2,xArea_3,xArea_4,xArea_5,xArea_6,xArea_7,xArea_8,xArea_9,xArea_10,xArea_11,xArea_12,xArea_13,xArea_14,xH2O_1,xH2O_2,xH2O_3,xH2O_4,xH2O_5,xH2O_6,xH2O_7,xH2O_8,xH2O_9,xH2O_10,xH2O_11,xH2O_12,xH2O_13,xH2O_14,xRadi_1,xRadi_2,xRadi_3,xRadi_4,xRadi_5,xRadi_6,xRadi_7,xRadi_8,xRadi_9,xRadi_10,xRadi_11,xRadi_12,xRadi_13,xRadi_14,xVol_1,xVol_2,xVol_3,xVol_4,xVol_5,xVol_6,xVol_7,xVol_8,xVol_9,xVol_10,xVol_11,xVol_12,xVol_13,xVol_14,k_cld_1,k_cld_2,k_cld_3,k_cld_4,k_cld_5,k_cld_6,k_mdl"

_kpp_statehet_val(sc::HetScenario, f::Symbol, i::Int) =
    i == 0 ? Float64(getproperty(sc, f)) : getproperty(sc, f)[i]

"""Derived header (prefix + State_Het table + K fallback) — must equal the
KPP_TIMELINE_HEADER literal (drift = the table and the literal diverged)."""
_kpp_derived_header() = join(vcat(["t_s", "suncos", "relhum", "temp", "numden",
                                   "h2o"],
                                  collect(first.(KPP_STATEHET_COLS)),
                                  ["k_cld_1", "k_cld_2", "k_cld_3", "k_cld_4",
                                   "k_cld_5", "k_cld_6", "k_mdl"]), ",")

"""Append one timeline row.  Monotonic-tick guard: the explicit t=0 dump,
the per-tick callback rows and the explicit final t_end row bookend the
grid exactly once each (a repeated/zero-length callback step must not
double-dump)."""
function kpp_dump_row!(io, last_t::Base.RefValue{Float64}, t::Float64,
                       sc::HetScenario, c::Dict{String,Float64},
                       h2o_cgs::Float64, kclds, mdl_kin)
    t <= last_t[] && return nothing
    last_t[] = t
    print(io, repr(round(Int, t)), ',', sc.SUNCOS, ',', sc.RELHUM, ',',
          sc.T, ',', sc.NUMDEN, ',', h2o_cgs)
    for (_, f, i) in KPP_STATEHET_COLS
        print(io, ',', _kpp_statehet_val(sc, f, i))
    end
    for kin in kclds
        print(io, ',', geos_het_k(kin, sc, c))
    end
    println(io, ',', geos_het_k(mdl_kin, sc, c))
    return nothing
end

# —— driver ———————————————————————————————————————————————————————————————
if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project=<ChemMechSim> julia_runner/drivers/het_box.jl <mech-name> [days] [solver] [frozen|diurnal] [zero|het|so2mp|state|deplete] [--export-scenario <dir>]"
    isempty(ARGS) && error(usage)
    const MECH_NAME = ARGS[1]
    const DAYS = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 2.0
    const T_END = DAYS * 86400.0
    const SOLVER = length(ARGS) >= 3 ? ARGS[3] : "rodas5p"
    const MODE = length(ARGS) >= 4 ? ARGS[4] : "diurnal"
    const SCEN = length(ARGS) >= 5 ? ARGS[5] : "zero"
    # --export-scenario <dir> (ARGS[6]/[7]): the instrumented re-run — same
    # scenario and solve, plus the same-grid dump (see the export bar above).
    # Without the flag nothing below changes (purely additive mode).
    const EXPORT_DIR = if length(ARGS) >= 6 && ARGS[6] == "--export-scenario"
        length(ARGS) == 7 || error(usage, " — --export-scenario needs <dir>")
        ARGS[7]
    else
        length(ARGS) <= 5 || error(usage)
        nothing
    end
    MODE in ("frozen", "diurnal") || error("het_box: mode must be frozen|diurnal, got '$MODE'")
    SCEN in ("zero", "het", "so2mp", "state", "deplete") ||
        error("het_box: scenario must be zero|het|so2mp|state|deplete, got '$SCEN'")
    # state/deplete's 2-arg statechain closure is incompatible with the export
    # block's 1-arg scenario call — reject here, not mid-run after timeline_io opens
    SCEN in ("state", "deplete") && EXPORT_DIR !== nothing &&
        error(usage, " — ", SCEN, " mode does not support --export-scenario")
    # Family layout: mechanisms/<family>/<mech>.yaml (BoxCore.find_mech_yaml
    # scans the family dirs; stems unique repo-wide)
    const SRC = find_mech_yaml(MECH_NAME)
    # Export runs divert solve outputs under the export dir — the frozen
    # reference CSVs in output/data/<mech>/ are comparison targets and must
    # never be rewritten (the sole sanctioned instrumented re-run).
    const OUTDIR = EXPORT_DIR === nothing ?
        joinpath(@__DIR__, "..", "output", "data", MECH_NAME) :  # data/figs split
        EXPORT_DIR
    mkpath(OUTDIR)

    println("loading ", basename(SRC), " ...")
    t_low = @elapsed lb = load_and_lower(SRC;
                                         rate_handlers = het_box_handlers(),
                                         photo_type = WrfPhotolysis,
                                         het_type = Union{GeosHetUptake,GeosKMT,
                                                          GeosKCld,GeosSo2MP,
                                                          GeosCloudMDL})
    mech = lb.mech
    @printf("  %d species, %d reactions (%d het rows)\n",
            length(mech.species), length(mech.reactions), length(lb.hets))
    @printf("  lowered in %.1f s (peak %.2f GiB)\n", t_low, Sys.maxrss() / 2^30)

    jt = load_jtable(joinpath(@__DIR__, "..", "data"), MODE, MECH_NAME)
    if MODE == "frozen"
        @printf("  %d photolysis reactions set from the frozen TUV-x table\n", length(lb.photos))
    else
        @printf("  diurnal table: %d steps x %d channels\n",
                length(jt.ptimes), length(jt.pchans))
    end

    # X_INIT: the het freeze shares the gas freeze's species set — reuse the
    # geoschem X_INIT (xinit_defaults.json key or wrf_box's built-in dict).
    xinit = Dict{String,Float64}(
        "N2" => 0.779, "H2O" => 0.012, "O2" => 0.209,
        "CH4" => 1.8e-6, "CO" => 1.5e-7, "O3" => 4.0e-8, "NO" => 5.0e-10,
        "NO2" => 2.0e-9, "H2O2" => 1.0e-9, "HNO3" => 5.0e-10,
        "ISOP" => 2.0 * PPB, "CH2O" => 1.0 * PPB, "MOH" => 1.0 * PPB,
        "HCOOH" => 0.2 * PPB)
    xinit_json = joinpath(@__DIR__, "..", "data", "xinit_defaults.json")
    if isfile(xinit_json)
        jdoc = YAML.load(read(xinit_json, String))
        key = haskey(jdoc, MECH_NAME) ? MECH_NAME : "geoschem_fullchem_tuvx"
        if jdoc isa Dict && haskey(jdoc, key) && jdoc[key] isa Dict
            xinit = Dict{String,Float64}(String(k) => Float64(v)
                                         for (k, v) in jdoc[key])
            println("  X_INIT from ", basename(xinit_json), " [$key]")
        end
    end
    # SO2 seeding (P3): the gas freeze's X_INIT carries no SO2, so the S(IV)
    # chain (K_CLD × 6, K_MT(1/4), the 4 SO2 halide rows) stays dormant —
    # the entry gate's SO2 v/v floor 1e-20 kills it even with a live cloud.
    # het mode seeds 0.4 ppb (urban-plume level) to show activation; zero
    # mode stays unseeded so the ZP comparison is exact.  so2mp rides the
    # same seed (its SO2-multiphase channels are the seeding's whole point).
    if SCEN != "zero" && !haskey(xinit, "SO2")
        xinit["SO2"] = 0.4 * PPB
        println("  SO2 seeded at 0.40 ppb (S(IV) activation)")
    end
    u0, dropped = build_u0(lb, xinit, C_AIR)
    for k in dropped
        @warn "X_INIT key '$(k)' matches no species in $(MECH_NAME) — dropped"
    end

    # het scenario: diurnal = the time-interpolated closure (SUNCOS from the
    # TUV-x solar sidecar, RELHUM diurnal) evaluated by the law's refresh
    # layer at t=0 and per 60 s tick; frozen = the constant base with the
    # frozen table's SUNCOS (noon, zenith 30°) instead of the literal 0.5.
    # state mode (Gap 3 Task 5, 2026-11-03) wraps the SAME per-mode base in
    # the statechain seam — the layer's 2-arg scenario form: LWC, cloud pH,
    # Mn/Fe metals, KaqHMS* and (fix ②, 2026-11-04) the five SO2uptkBy*
    # γ's derive per tick from the live c dict — statechain segment ⑥
    # transcribes HSF's SetStateHet gamma chain, so no gamma_SO2_* literals
    # ride the base (rows absent on 14.5.0 ignore the derived fields).
    scenario = if SCEN == "zero"
        nothing
    elseif SCEN == "state" || SCEN == "deplete"
        # KaqHMS sensitivity (Task 4, adjudicated — both values correct in
        # their own frames): the so2mp mode's literals (KaqHMS 3.6e-7,
        # KaqHMS2 1.08e-21) assume AteAeropH = pH 4, while statechain derives
        # the box-artifact-true values 3.5325e-11 / 1.0733e-25 (h_a = 1 mol/L
        # — the KPP box never fills AteAeropH), 10191×/10062× apart — a
        # scenario-choice sensitivity, not a bug; so2mp stays frozen.
        base_scen = with_overrides(prescribed_scenario(); QL = 1.0e-6)
        suncos = load_solar(joinpath(@__DIR__, "..", "data"), MODE, MECH_NAME)
        base_at = MODE == "diurnal" ? scenario_fun(base_scen, suncos) :
            (_ -> with_overrides(base_scen; SUNCOS = suncos(0.0)))
        if SCEN == "state"
            (t, c) -> statechain(base_at(t), c)
        else
            # deplete: the SAME statechain seam, but every PRESCRIBED educt
            # reads its LIVE state concentration instead of the constant
            # literal — the 6 option-B reservoirs (seeded at the pin values
            # below, depleted by the wrapped layer) AND the 4 gas-educt
            # strips (H2O/HCl/HBr — their tracers evolve natively, exactly
            # what the KPP ODE reads)
            (t, c) -> begin
                b = base_at(t)
                statechain(with_overrides(b;
                    educt_conc = Dict(k => get(c, k, v)
                                      for (k, v) in b.educt_conc)), c)
            end
        end
    else
        base_scen = SCEN == "so2mp" ? so2mp_scenario() : prescribed_scenario()
        suncos = load_solar(joinpath(@__DIR__, "..", "data"), MODE, MECH_NAME)
        MODE == "diurnal" ? scenario_fun(base_scen, suncos) :
            with_overrides(base_scen; SUNCOS = suncos(0.0))
    end
    # direction A step 1: the refresh protocol (rate arithmetic, unit fold,
    # c-species derivation, callback grid) lives in the LAW module — the
    # driver builds the layer and hands it to BoxCore, nothing else.
    layer = scenario === nothing ? nothing :
            geos_het_layer(lb; scenario = scenario)

    # —— deplete-mode wiring (the knife-edge experiment — see the header) ——
    # fix ④: on the UNSTRIPPED variant the reservoirs are state REACTANTS and
    # the RHS consumes them natively — the solve then carries a positivity
    # guard scoped to exactly those 6 (SO2 legitimately ends negative in the
    # K_CLD ÷[SO2] compensation rows; a global guard aborts rodas5p)
    positive_guard = nothing
    if SCEN == "deplete"
        Xd = GeosHetRates.ODE_X
        for r in DEPLETE_RESERVOIRS
            u0[r] = base_scen.educt_conc[r] / Xd
        end
        uidx = Dict(String(getname(u)) => i for (i, u) in enumerate(unknowns(lb.sys)))
        missing_res = [r for r in DEPLETE_RESERVOIRS if !haskey(uidx, r)]
        isempty(missing_res) ||
            error("deplete: reservoir species missing from the state: ",
                  join(missing_res, ", "))
        # one consumer entry per STRIPPED (prescribed-educt) row: (educt, ν,
        # kin, reactants).  ν=2 on K_MT(1)/(4) mirrors the original equations'
        # `- SALAAL`/`- SALCAL` alkalinity-return product tokens (gckpp Vdot
        # ground truth: Vdot(SALAAL) = -2·A(1) - A(2) - A(3)); every
        # GeosHetUptake strip is ν=1.  Reactants are the POST-strip row's,
        # name-resolved (ReactionData.reactants is Dict{SpeciesID,Float64})
        # — the mass action the RHS itself uses; the reservoir's own factor
        # comes folded through geos_het_k's kIIR1Ltd educt fold.  The
        # stripped GAS educts (H2O/HCl/HBr on the 4 uptake rows) are
        # consumers too: their educt_conc goes live as well (KPP parity —
        # its ODE reads the evolving tracers), they just take no seed
        # (their state comes from X_INIT / gas chemistry, same as the KPP
        # IC).  Fix ④ (the UNSTRIPPED variant): keeper rows
        # (`state-second-order` uptake, `state_educt` K_MT) stay OUT of this
        # list — their educt is a state REACTANT, the RHS itself consumes
        # it, and double-bookkeeping through the Euler decrement would
        # subtract the flux twice.  A variant run therefore lands here with
        # ZERO consumers: the Euler wrap below is skipped and the solve
        # carries the positivity guard instead (the reservoirs' stiff
        # fuel-out at cE→1⁺ would otherwise step past zero).
        spname = Dict(sp.id => sp.name for sp in lb.mech.species)
        consumers = Vector{Tuple{String,Float64,Any,Dict{String,Float64}}}()
        for h in lb.hets
            rxs = lb.mech.reactions[h.j].reactants
            named = Dict(spname[i] => v for (i, v) in rxs)
            if h.kin isa GeosHetUptake && h.kin.second_order !== nothing
                push!(consumers, (h.kin.second_order, 1.0, h.kin, named))
            elseif h.kin isa GeosKMT && !h.kin.state_educt
                nu = (h.kin.index == 1 || h.kin.index == 4) ? 2.0 : 1.0
                push!(consumers, (h.kin.educt, nu, h.kin, named))
            end
        end
        global positive_guard = isempty(consumers) ? DEPLETE_RESERVOIRS : nothing
        if isempty(consumers)
            @printf("  deplete (unstripped variant): %d keeper rows consume the ",
                    count(h -> (h.kin isa GeosHetUptake &&
                                h.kin.state_second_order !== nothing) ||
                               (h.kin isa GeosKMT && h.kin.state_educt), lb.hets))
            println(" reservoirs natively (no Euler wrap; positivity guard ",
                    "on ", join(DEPLETE_RESERVOIRS, "/"), ")")
        else
        live_educts = sort!(unique!([cn[1] for cn in consumers]))
        missing_ed = [e for e in live_educts if !haskey(uidx, e)]
        isempty(missing_ed) ||
            error("deplete: live educt species missing from the state: ",
                  join(missing_ed, ", "))
        per_res = Dict(r => count(cn -> cn[1] == r, consumers)
                       for r in DEPLETE_RESERVOIRS)
        @printf("  deplete: %d stripped consumer rows over %d live educts; seeded %s (K_MT 1/4 at ν=2)\n",
                length(consumers), length(live_educts),
                join(["$r=$(per_res[r])" for r in DEPLETE_RESERVOIRS], " "))
        # consumption flux [molec/cm³/s] at (sc, c) per educt: the pure-CGS
        # Fortran-reference row rate × the post-strip mass action, ν per row
        reservoir_flux = (sc, c) -> begin
            f = Dict(e => 0.0 for e in live_educts)
            for (educt, nu, kin, reactants) in consumers
                ma = prod(get(c, sp, 0.0)^v for (sp, v) in reactants)
                f[educt] += nu * geos_het_k(kin, sc, c) * ma
            end
            return f
        end
        cspecies = geos_het_c_species(lb.hets)
        cvec = u -> Dict{String,Float64}(nm => u[uidx[nm]] * Xd
                                         for nm in cspecies if haskey(uidx, nm))
        c0map = d -> Dict{String,Float64}(nm => d[nm] * Xd
                                          for nm in cspecies if haskey(d, nm))
        # the t=0 cache (the layer's init-pass state): fluxes over [0, 60]
        c0 = c0map(u0)
        flux_cache = Ref(reservoir_flux(scenario(0.0, c0), c0))
        dt_het = 60.0
        orig_cb = layer.cb
        layer = (init = layer.init,
                 cb = DiscreteCallback(orig_cb.condition, integ -> begin
                     # (1) Euler-decrement every live educt by the PREVIOUS
                     #     interval's cached fluxes (ZOH: those rates were
                     #     computed at that interval's start), clamped ≥ 0;
                     # (2) the layer's own refresh — its params now see the
                     #     depleted state (KPP parity: rates from the
                     #     tick-start C);
                     # (3) re-cache the fluxes at the fresh (sc, c).
                     for e in live_educts
                         integ.u[uidx[e]] = max(integ.u[uidx[e]] -
                                                flux_cache[][e] * dt_het / Xd, 0.0)
                     end
                     orig_cb.affect!(integ)
                     c2 = cvec(integ.u)
                     flux_cache[] = reservoir_flux(scenario(integ.t, c2), c2)
                     return nothing
                 end; save_positions = (false, false)),
                 tstops = layer.tstops)
        end
    end

    # —— --export-scenario wiring (additive; skips entirely without the flag)
    timeline_io = nothing
    kpp_last_t = Ref(-1.0)
    if EXPORT_DIR !== nothing
        scenario === nothing &&
            error("--export-scenario needs a live het scenario (zero mode has nothing to export)")
        kclds = [h.kin for h in lb.hets if h.kin isa GeosKCld]
        mdl_kins = [h.kin for h in lb.hets if h.kin isa GeosCloudMDL]
        length(kclds) == 6 ||
            error("export: want exactly 6 GeosKCld rows, got ", length(kclds))
        length(mdl_kins) == 1 ||
            error("export: want exactly 1 GeosCloudMDL row, got ", length(mdl_kins))
        [k.index for k in kclds] == collect(1:6) ||
            error("export: GeosKCld rows are not K_CLD(1..6) in YAML reaction order")
        _kpp_derived_header() == KPP_TIMELINE_HEADER ||
            error("export: KPP_TIMELINE_HEADER literal drifted from KPP_STATEHET_COLS")
        # the dumped c dict mirrors the layer's own state read (same names,
        # same mol/m³ -> molec/cm³ fold); the K fallback columns ride
        # geos_het_k — pure CGS, the Fortran module-array contract
        kpp_X = GeosHetRates.ODE_X
        kpp_scen_at = scenario isa Function ? scenario : (_ -> scenario)
        kpp_cspecies = geos_het_c_species(lb.hets)
        kpp_uidx = Dict(String(getname(u)) => i
                        for (i, u) in enumerate(unknowns(lb.sys)))
        haskey(kpp_uidx, "H2O") ||
            error("export: H2O is not a state unknown — cannot dump the h2o column")
        # positional-state c (the per-tick callback + the final solve row):
        # mirrors the layer's own read — unknowns positions, mol/m³ ->
        # molec/cm³ fold
        kpp_c = u -> Dict{String,Float64}(nm => u[kpp_uidx[nm]] * kpp_X
                                          for nm in kpp_cspecies
                                          if haskey(kpp_uidx, nm))
        # name-dict c (the t=0 dump over build_u0's Dict, before any solve)
        kpp_c0 = d -> Dict{String,Float64}(nm => d[nm] * kpp_X
                                           for nm in kpp_cspecies
                                           if haskey(d, nm))
        timeline_io = open(joinpath(EXPORT_DIR, "timeline.csv"), "w")
        println(timeline_io, KPP_TIMELINE_HEADER)
        # explicit t=0 dump (DiscreteCallbacks first fire at the END of the
        # first grid step — same construction as the layer's init pass)
        kpp_dump_row!(timeline_io, kpp_last_t, 0.0, kpp_scen_at(0.0),
                      kpp_c0(u0), u0["H2O"] * kpp_X, kclds, mdl_kins[1])
        open(joinpath(EXPORT_DIR, "ic_het.csv"), "w") do fh
            println(fh, "species,value_molec_cm3")
            for nm in sort!(collect(keys(u0)))
                println(fh, nm, ",", u0[nm] * kpp_X)
            end
        end
        open(joinpath(EXPORT_DIR, "educt_pin.csv"), "w") do fh
            println(fh, "species,value_molec_cm3")
            for nm in sort!(collect(keys(base_scen.educt_conc)))
                println(fh, nm, ",", base_scen.educt_conc[nm])
            end
        end
        @printf("  export: timeline %d cols; ic_het %d species; educt_pin %d species\n",
                length(split(KPP_TIMELINE_HEADER, ",")), length(u0),
                length(base_scen.educt_conc))
        # wrap the layer callback: original refresh FIRST, then the dump on
        # the SAME DiscreteCallback (the layer's own condition/grid) — every
        # dumped row is exactly the state the refresh just consumed
        orig_cb = layer.cb
        layer = (init = layer.init,
                 cb = DiscreteCallback(orig_cb.condition,
                                       integ -> (orig_cb.affect!(integ);
                                                 kpp_dump_row!(timeline_io,
                                                               kpp_last_t,
                                                               integ.t,
                                                               kpp_scen_at(integ.t),
                                                               kpp_c(integ.u),
                                                               integ.u[kpp_uidx["H2O"]] * kpp_X,
                                                               kclds,
                                                               mdl_kins[1]);
                                                 nothing);
                                       save_positions = (false, false)),
                 tstops = layer.tstops)
        println("  export mode: solve outputs divert under ", EXPORT_DIR,
                " (frozen reference CSVs untouched)")
    end

    if layer === nothing
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het ZERO-perturbation) ...")
    elseif SCEN == "state" || SCEN == "deplete"
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het STATE-DERIVED scenario;",
                " $(length(lb.hets)) rows, c reads ",
                length(geos_het_c_species(lb.hets)), " species) ...")
    elseif scenario isa Function
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het TIME-INTERPOLATED scenario;",
                " $(length(lb.hets)) rows, c reads ",
                length(geos_het_c_species(lb.hets)), " species) ...")
    else
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het constant scenario;",
                " $(length(lb.hets)) rows, c reads ",
                length(geos_het_c_species(lb.hets)), " species) ...")
    end
    t_sol = @elapsed r = solve_run(lb; u0 = u0, days = DAYS, temperature = T0,
                                   solver_name = SOLVER, mode = MODE, j_scale = 1.0,
                                   jtable = jt, progress = nothing,
                                   het_layer = layer,
                                   positive_species = positive_guard)
    @printf("  solved in %.1f s\n", t_sol)

    if timeline_io !== nothing
        # the solver may return control at t_end without a final callback
        # fire — emit the last tick from the final solution row so the grid
        # is exactly 0:60:t_end (5761 rows for the 4-day run)
        if kpp_last_t[] < T_END - 0.5
            kpp_dump_row!(timeline_io, kpp_last_t, r.t[end],
                          kpp_scen_at(r.t[end]), kpp_c(r.u[end, :]),
                          r.u[end, kpp_uidx["H2O"]] * kpp_X, kclds, mdl_kins[1])
        end
        close(timeline_io)
        @printf("  export: timeline %d rows (0:60:%d s) -> %s\n",
                round(Int, kpp_last_t[] ÷ 60.0) + 1, round(Int, T_END),
                joinpath(EXPORT_DIR, "timeline.csv"))
    end

    print_summary(r; watch = ["O3", "NO", "NO2", "OH", "HO2", "HO", "ISOP",
                              "CH2O", "H2O2", "HNO3", "N2O5", "SO2", "SO4",
                              "HMS", "PSO4AQ"], t_end = T_END)

    suffix = MODE == "diurnal" ? "box_states_diurnal" : "box_states"
    csv = joinpath(OUTDIR, SCEN == "zero" ? suffix * ".csv" : suffix * "_" * SCEN * ".csv")
    open(csv, "w") do io
        write_csv(io, r)
    end
    println("\nstates written to ", csv)
end
