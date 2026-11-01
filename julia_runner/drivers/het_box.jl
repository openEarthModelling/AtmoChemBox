# GEOS-Chem fullchem HETEROGENEOUS-uptake box driver (self-contained; lives in
# the kpp-cantera-converter_geoschem repository).
#
#   julia --project=<ChemMechSim> julia_runner/drivers/het_box.jl <mech-name> [days] [solver] [frozen|diurnal] [zero|het]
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
sea-salt halide molalities, aqueous H⁺ concentrations — NOT pH values, the
`ph*` fields are [H⁺] in mol/L — Br/Cl ratios, cloud/film fractions, ice
thetas); P3 (2026-10-31) adds the AQCHEM_SO2 inputs (in-cloud LWC,
pressure, transition-metal molalities — cloud H⁺ reuses phCloud, cloud
fraction reuses CldFr); Gap 3 will source these and the remaining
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
        phCloud = 1.0e-4, phSSA1 = 2.0e-4, phSSA2 = 3.0e-4,   # [H⁺] mol/L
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
        # metals.  CldFr 0.05 > 1e-4 and phCloud 1e-4 > 0 open the SET_SO2
        # entry gate; SO2 comes from the het-mode X_INIT seeding.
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

"""Rebuild the immutable @kwdef HetScenario with `kw...` fields overridden
(merged NamedTuple splatted into the constructor)."""
function with_overrides(base::HetScenario; kw...)
    fields = NamedTuple{fieldnames(typeof(base))}(
        ntuple(i -> getfield(base, i), fieldcount(typeof(base))))
    return HetScenario(; merge(fields, values(kw))...)
end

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

# —— driver ———————————————————————————————————————————————————————————————
if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project=<ChemMechSim> julia_runner/drivers/het_box.jl <mech-name> [days] [solver] [frozen|diurnal] [zero|het|so2mp]"
    isempty(ARGS) && error(usage)
    const MECH_NAME = ARGS[1]
    const DAYS = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 2.0
    const T_END = DAYS * 86400.0
    const SOLVER = length(ARGS) >= 3 ? ARGS[3] : "rodas5p"
    const MODE = length(ARGS) >= 4 ? ARGS[4] : "diurnal"
    const SCEN = length(ARGS) >= 5 ? ARGS[5] : "zero"
    MODE in ("frozen", "diurnal") || error("het_box: mode must be frozen|diurnal, got '$MODE'")
    SCEN in ("zero", "het", "so2mp") ||
        error("het_box: scenario must be zero|het|so2mp, got '$SCEN'")
    # Family layout: mechanisms/<family>/<mech>.yaml (BoxCore.find_mech_yaml
    # scans the family dirs; stems unique repo-wide)
    const SRC = find_mech_yaml(MECH_NAME)
    const OUTDIR = joinpath(@__DIR__, "..", "output", "data", MECH_NAME)  # data/figs split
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
    scenario = if SCEN == "zero"
        nothing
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
    if layer === nothing
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het ZERO-perturbation) ...")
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
                                   het_layer = layer)
    @printf("  solved in %.1f s\n", t_sol)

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
