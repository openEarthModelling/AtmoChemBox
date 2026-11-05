# het/scenarios.jl — the prescribed het scenario machine + the KPP
# reference-box timeline serialization.  2026-11-05 driver extraction
# (analysis-report architecture item 1): moved VERBATIM from
# drivers/het_box.jl — the driver keeps only its CLI, and
# drivers/het_row_dump.jl includes this module instead of including the
# driver as a library.
#
# Contents (definition order preserved from the driver):
#   * scenario constants T0/P0/R_GAS/C_AIR/PPB (same physical setup as
#     wrf_box.jl) — module-owned, NOT exported; drivers alias
#     (`const T0 = GeosHetRates.T0`)
#   * prescribed_scenario() — the Gap-2 first-wiring mid-latitude polluted
#     aerosol box (P2 halide proxies, P3 aqueous inputs, ⑤b pH-value
#     semantics, the 2026-11-04 derived wet volumes + H_PLUS=0 pin)
#   * relhum_t / scenario_fun — the time-interpolated diurnal closure
#   * so2mp_scenario() — the 14.8.0 SO2-multiphase overlay
#   * KPP_STATEHET_COLS / KPP_TIMELINE_HEADER / _kpp_derived_header /
#     kpp_dump_row! — the --export-scenario timeline serialization
#     (Phase-1 Task 3; tests/test_kpp_phase1_export.py extracts the header
#     literal from THIS file).  Not exported: drivers reach them
#     module-qualified.

# —— scenario constants (same physical setup as wrf_box.jl) ————————————————
const T0    = 298.0        # K
const P0    = 101325.0     # Pa
const R_GAS = 8.31446      # J/(mol·K)
const C_AIR = P0 / (R_GAS * T0)   # total air [mol/m³] ≈ 40.9
const PPB   = 1.0e-9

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
    # ★ 2026-11-04 het-parity fix: wet volumes are DERIVED from the (area,
    # radi) geometry exactly as fullChem_SetStateHet :183-190 derives them
    # (aClVol = aClArea*aClRadi/3, xVol = xArea*xRadi/3) — the Fortran host
    # chain has NO path that consumes independent volume values, so a free
    # aClVol literal diverges the N2O5_InorgOrg reactor against the KPP
    # reference box (the old 2.0e-11 literal was 6x the derived 3.33e-12;
    # with the flat 1.0e-12 xVol default it also shifted volRatioDry off 1,
    # opening the organic-coating resistor — together ~30x on the
    # N2O5+SALACL/SALCCl rows and the whole ClNO2 chain downstream).
    xarea = [1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7,
             2.0e-7, 1.0e-7, 5.0e-7, 1.0e-7, 1.0e-7, 1.0e-7, 1.0e-7]
    xradi = fill(0.8e-5, 14)
    acl_area, acl_radi = 1.0e-7, 1.0e-4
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
        xArea = xarea,
        xRadi = xradi,
        xVol = xarea .* xradi ./ 3,               # derived (see block comment)
        aClArea = acl_area, aClRadi = acl_radi,
        aClVol = acl_area * acl_radi / 3,         # derived (see block comment)
        AWATER_FINE = 10.0, AWATER_COARSE = 2.0,   # µg/m³
        # 11-entry SLA lookup (P2 widened 6 → 11; halide rows read 3-5, 7-11)
        KHETI_SLA = [1.0e-4, 5.0e-5, 4.0e-4, 2.0e-4, 6.0e-4, 3.0e-5,
                     7.0e-5, 8.0e-5, 9.0e-5, 1.05e-4, 1.1e-4],
        f_Acid_SSA = 0.5, f_Acid_SSC = 0.5,
        # ★ 2026-11-04 het-parity fix: upstream 14.8.0 NEVER writes H%H_plus
        # (fullChem_SetStateHet:209 has the only would-be writer COMMENTED
        # OUT) — EpoxUptkGamma's HPLUS channel and its /30 doScale see 0 in
        # the real Fortran chain, and the K_HSO4·HSO4_molal channel alone
        # carries IEPOX.  The old 1.0e-4 literal opened a Julia-only
        # channel and ~49x-ed the IEPOX γ vs the reference box.
        H_PLUS = 0.0,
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
  10^(-phCloud) = 1e-4 mol/L (the phCloud=4.0 literal; H_PLUS itself is
  pinned 0 for upstream parity, see prescribed_scenario):
  3.6e3 * 1e-14/1e-4 = 3.6e-7   [1/s]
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

"""Named 2-arg statechain closures (driver-kit refactor C1, 2026-11-05) —
was het_box.jl's state/deplete branch (≈:248-263) with het_row_dump.jl
carrying a verbatim copy (:69-79); one definition now, both drivers
consume.  `base_at` is the 1-arg time-interpolated base (`scenario_fun`
diurnal shape or a frozen-mode constant `_ -> base`)."""
state_scenario(base_at)   = (t, c) -> statechain(base_at(t), c)

"""deplete: the SAME statechain seam as `state_scenario`, but every
PRESCRIBED educt reads its LIVE state concentration instead of the
constant literal — per-key `get(c, k, v)` backfill over the base
`educt_conc` (absent keys keep the base literal, sibling keys untouched):
the knife-edge experiment where the option-B reservoirs deplete through
the solve and the gas-educt tracers evolve natively, exactly what the
KPP ODE reads."""
deplete_scenario(base_at) = (t, c) -> begin
    b = base_at(t)
    statechain(with_overrides(b;
        educt_conc = Dict(k => get(c, k, v) for (k, v) in b.educt_conc)), c)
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
