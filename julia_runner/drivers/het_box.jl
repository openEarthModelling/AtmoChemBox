# GEOS-Chem fullchem HETEROGENEOUS-uptake box driver (self-contained; lives in
# the kpp-cantera-converter_geoschem repository).
#
#   julia --project=<ChemMechSim> julia_runner/drivers/het_box.jl <mech-name> [days] [solver] [frozen|diurnal] [zero|het|so2mp|state|deplete]
#          [--export-scenario <dir>]   (KPP reference-box export, Phase-1
#                                       Task 3 — the timeline serialization
#                                       lives in GEOS_Chem_Het state/scenarios.jl)
#          [--backend legacy|interfaces]   (14.8.0 fullchem R784 opt-in)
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
# own layer (GEOS_Chem_Het.geos_chem_het_layer) — this driver only builds the
# layer and hands it to BoxCore.
#
# Scenario modes (last CLI arg):
#   zero — NO scenario passed: het parameters keep their default 0 and the box
#          is dynamically identical to the gas-only freeze (the documented
#          zero-perturbation regression mode; species set is the same 357;
#          SO2 stays unseeded — the S(IV) chain stays dormant).
#   het  — the prescribed HetScenario (GEOS_Chem_Het.prescribed_scenario,
#          Gap-2 wiring, step 3 adds time interpolation): mid-latitude
#          polluted urban aerosol/cloud state,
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
# Only the interfaces backend loads ChemMechSim.Interfaces.

using ChemMechSim
using ModelingToolkit
using ModelingToolkit: getname
using OrdinaryDiffEq
using SciMLBase
using Printf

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

include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
using .GEOS_Chem_Gas
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Het.jl"))
using .GEOS_Chem_Het
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "host.jl"))  # het_box_handlers
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
using .BoxCore

# —— scenario constants moved to GEOS_Chem_Het (state/scenarios.jl, 2026-11-05
# driver extraction, verbatim); aliased here for the main block's
# X_INIT/temperature wiring.  P0/R_GAS moved unaliased — only the C_AIR
# derivation inside prescribed_scenario() read them ————————————————————————
const T0    = GEOS_Chem_Het.T0
const C_AIR = GEOS_Chem_Het.C_AIR
const PPB   = GEOS_Chem_Het.PPB

# —— driver ———————————————————————————————————————————————————————————————
if abspath(PROGRAM_FILE) == @__FILE__
    usage = "usage: julia --project=<ChemMechSim> julia_runner/drivers/het_box.jl <mech-name> [days] [solver] [frozen|diurnal] [zero|het|so2mp|state|deplete] [--export-scenario <dir>] [--backend legacy|interfaces]"
    args = copy(ARGS)
    const BACKEND = Symbol(something(flag_value(args, "--backend"), "legacy"))
    BACKEND in (:legacy, :interfaces) || error(usage)
    backend_flag = findfirst(==("--backend"), args)
    isnothing(backend_flag) || deleteat!(args, backend_flag:backend_flag+1)
    isempty(args) && error(usage)
    const MECH_NAME = args[1]
    const DAYS = parse(Float64, arg_or(args, 2, "2.0"))
    const T_END = DAYS * 86400.0
    const SOLVER = arg_or(args, 3, "rodas5p")
    const MODE = arg_or(args, 4, "diurnal")
    const SCEN = arg_or(args, 5, "zero")
    # --export-scenario <dir> (trailing ARGS[6]/[7]): the instrumented
    # re-run — same scenario and solve, plus the same-grid dump (see the
    # export bar above).  Without the flag nothing below changes (purely
    # additive mode).
    export_dir = flag_value(args, "--export-scenario")
    if export_dir === nothing
        length(args) <= 5 || error(usage)
    else
        length(args) == 7 || error(usage, " — --export-scenario needs <dir>")
    end
    const EXPORT_DIR = export_dir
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
    const OUTDIR = if EXPORT_DIR !== nothing
        EXPORT_DIR
    elseif BACKEND === :interfaces
        joinpath(@__DIR__, "..", "output", "interfaces", MECH_NAME)
    else
        joinpath(@__DIR__, "..", "output", "data", MECH_NAME)
    end
    mkpath(OUTDIR)

    println("loading ", basename(SRC), " ...")
    if BACKEND === :interfaces
        include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "interfaces", "GEOS_Chem_Interfaces.jl"))
        t_low = @elapsed interface_run = GEOS_Chem_Interfaces.load_box(SRC; backend=BACKEND,
                                                                      disabled=SCEN == "zero")
        lb = interface_run.box
        println("  R784.c1 uses interfaces (14 aerosol bins and one cloud coefficient)")
    else
        t_low = @elapsed lb = load_and_lower(SRC; rate_handlers=het_box_handlers(),
            photo_type=Photolysis, het_type=Union{GEOS_Chem_HetUptake,GEOS_Chem_KMT,
                                                 GEOS_Chem_KCld,GEOS_Chem_So2MP,GEOS_Chem_CloudMDL})
    end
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
    # geoschem X_INIT (xinit_defaults.json key with the unconditional tuvx
    # fallback — BoxCore.load_xinit; default = the built-in dict below).
    xinit = load_xinit(MECH_NAME;
                       default = Dict{String,Float64}(
                           "N2" => 0.779, "H2O" => 0.012, "O2" => 0.209,
                           "CH4" => 1.8e-6, "CO" => 1.5e-7, "O3" => 4.0e-8,
                           "NO" => 5.0e-10, "NO2" => 2.0e-9, "H2O2" => 1.0e-9,
                           "HNO3" => 5.0e-10, "ISOP" => 2.0 * PPB,
                           "CH2O" => 1.0 * PPB, "MOH" => 1.0 * PPB,
                           "HCOOH" => 0.2 * PPB),
                       fallback = "geoschem_fullchem_tuvx")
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
        # state = the pure statechain seam; deplete = the SAME seam with every
        # PRESCRIBED educt reading its LIVE state concentration (the 6
        # option-B reservoirs seeded below AND the 4 gas-educt strips' native
        # tracers) — the named constructors live in GEOS_Chem_Het
        # het/scenarios.jl (driver-kit refactor C1, 2026-11-05; was
        # driver-local closures here)
        SCEN == "state" ? state_scenario(base_at) : deplete_scenario(base_at)
    else
        base_scen = SCEN == "so2mp" ? so2mp_scenario() : prescribed_scenario()
        suncos = load_solar(joinpath(@__DIR__, "..", "data"), MODE, MECH_NAME)
        MODE == "diurnal" ? scenario_fun(base_scen, suncos) :
            with_overrides(base_scen; SUNCOS = suncos(0.0))
    end
    # direction A step 1: the refresh protocol (rate arithmetic, unit fold,
    # c-species derivation, callback grid) lives in the LAW module — the
    # driver builds the layer and hands it to BoxCore, nothing else.
    layer = if scenario === nothing
        nothing
    elseif BACKEND === :interfaces
        GEOS_Chem_Interfaces.refresh_layer(interface_run; scenario, temperature=T0)
    else
        geos_chem_het_layer(lb; scenario)
    end

    # —— deplete-mode wiring (the knife-edge experiment — see the header) ——
    # fix ④: on the UNSTRIPPED variant the reservoirs are state REACTANTS and
    # the RHS consumes them natively — the solve then carries a positivity
    # guard scoped to exactly those 6 (SO2 legitimately ends negative in the
    # K_CLD ÷[SO2] compensation rows; a global guard aborts rodas5p)
    positive_guard = nothing
    if SCEN == "deplete"
        Xd = GEOS_Chem_Het.ODE_X
        # ⑤c (2026-11-04, row-792 closeout): the KPP chain stores sea-salt
        # ALKALINITY in H+-equivalent units — fullchem_ConvertAlkToEquiv
        # rescales C(SALAAL/SALCAL) *= MW·7e-5 (MW=31.4) before the K_MT
        # folds and the ODE burn, so the hetd box's burn budget is
        # 8.79e5/2.20e6 equivalents, NOT 4e8/1e9 molecules.  Seeding the 2
        # alkalinity reservoirs at the converted scale reproduces the KPP
        # fold values exactly (r_3 = k_ex/8.79e5, r_6 = k_ex/2.20e6 — both
        # verified 6-digit against the hetrow dump) and the NIT/NITs burn
        # budget (KPP caps at ~2.2e6; the molec seed filled 1.0e9 — the
        # 455x NITs gap that suppressed N2O5+SALCCL's wet-branch gamma via
        # the M_NIT term).  SALACL/SALCCL/BrSALA/BrSALC are NOT converted
        # by the Fortran (only the 2 alkalinity species) — they keep the
        # molec seeds.
        ALK_EQUIV = 31.4 * 7.0e-5
        for r in DEPLETE_RESERVOIRS
            v = base_scen.educt_conc[r]
            (r == "SALAAL" || r == "SALCAL") && (v *= ALK_EQUIV)
            u0[r] = v / Xd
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
        # GEOS_Chem_HetUptake strip is ν=1.  Reactants are the POST-strip row's,
        # name-resolved (ReactionData.reactants is Dict{SpeciesID,Float64})
        # — the mass action the RHS itself uses; the reservoir's own factor
        # comes folded through geos_chem_het_k's kIIR1Ltd educt fold.  The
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
            if h.kin isa GEOS_Chem_HetUptake && h.kin.second_order !== nothing
                push!(consumers, (h.kin.second_order, 1.0, h.kin, named))
            elseif h.kin isa GEOS_Chem_KMT && !h.kin.state_educt
                nu = (h.kin.index == 1 || h.kin.index == 4) ? 2.0 : 1.0
                push!(consumers, (h.kin.educt, nu, h.kin, named))
            end
        end
        global positive_guard = isempty(consumers) ? DEPLETE_RESERVOIRS : nothing
        if isempty(consumers)
            @printf("  deplete (unstripped variant): %d keeper rows consume the ",
                    count(h -> (h.kin isa GEOS_Chem_HetUptake &&
                                h.kin.state_second_order !== nothing) ||
                               (h.kin isa GEOS_Chem_KMT && h.kin.state_educt), lb.hets))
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
                f[educt] += nu * geos_chem_het_k(kin, sc, c) * ma
            end
            return f
        end
        cspecies = geos_chem_het_c_species(lb.hets)
        cvec = u -> Dict{String,Float64}(nm => u[uidx[nm]] * Xd
                                         for nm in cspecies if haskey(uidx, nm))
        c0map = d -> Dict{String,Float64}(nm => d[nm] * Xd
                                          for nm in cspecies if haskey(d, nm))
        # the t=0 cache (the layer's init-pass state): fluxes over [0, 60]
        c0 = c0map(u0)
        flux_cache = Ref(reservoir_flux(scenario(0.0, c0), c0))
        dt_het = 60.0
        orig_cb = layer.cb
        layer = (; layer...,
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
                 end; save_positions = (false, false)))
        end
    end

    # —— --export-scenario wiring (additive; skips entirely without the flag)
    timeline_io = nothing
    kpp_last_t = Ref(-1.0)
    if EXPORT_DIR !== nothing
        scenario === nothing &&
            error("--export-scenario needs a live het scenario (zero mode has nothing to export)")
        kclds = [h.kin for h in lb.hets if h.kin isa GEOS_Chem_KCld]
        mdl_kins = [h.kin for h in lb.hets if h.kin isa GEOS_Chem_CloudMDL]
        length(kclds) == 6 ||
            error("export: want exactly 6 GEOS_Chem_KCld rows, got ", length(kclds))
        length(mdl_kins) == 1 ||
            error("export: want exactly 1 GEOS_Chem_CloudMDL row, got ", length(mdl_kins))
        [k.index for k in kclds] == collect(1:6) ||
            error("export: GEOS_Chem_KCld rows are not K_CLD(1..6) in YAML reaction order")
        GEOS_Chem_Het._kpp_derived_header() == GEOS_Chem_Het.KPP_TIMELINE_HEADER ||
            error("export: KPP_TIMELINE_HEADER literal drifted from KPP_STATEHET_COLS")
        # the dumped c dict mirrors the layer's own state read (same names,
        # same mol/m³ -> molec/cm³ fold); the K fallback columns ride
        # geos_chem_het_k — pure CGS, the Fortran module-array contract
        kpp_X = GEOS_Chem_Het.ODE_X
        kpp_scen_at = scenario isa Function ? scenario : (_ -> scenario)
        kpp_cspecies = geos_chem_het_c_species(lb.hets)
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
        println(timeline_io, GEOS_Chem_Het.KPP_TIMELINE_HEADER)
        # explicit t=0 dump (DiscreteCallbacks first fire at the END of the
        # first grid step — same construction as the layer's init pass)
        GEOS_Chem_Het.kpp_dump_row!(timeline_io, kpp_last_t, 0.0, kpp_scen_at(0.0),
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
                length(split(GEOS_Chem_Het.KPP_TIMELINE_HEADER, ",")), length(u0),
                length(base_scen.educt_conc))
        # wrap the layer callback: original refresh FIRST, then the dump on
        # the SAME DiscreteCallback (the layer's own condition/grid) — every
        # dumped row is exactly the state the refresh just consumed
        orig_cb = layer.cb
        layer = (; layer...,
                 cb = DiscreteCallback(orig_cb.condition,
                                       integ -> (orig_cb.affect!(integ);
                                                 GEOS_Chem_Het.kpp_dump_row!(timeline_io,
                                                               kpp_last_t,
                                                               integ.t,
                                                               kpp_scen_at(integ.t),
                                                               kpp_c(integ.u),
                                                               integ.u[kpp_uidx["H2O"]] * kpp_X,
                                                               kclds,
                                                               mdl_kins[1]);
                                                 nothing);
                                       save_positions = (false, false)))
        println("  export mode: solve outputs divert under ", EXPORT_DIR,
                " (frozen reference CSVs untouched)")
    end

    if layer === nothing
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het ZERO-perturbation) ...")
    elseif SCEN == "state" || SCEN == "deplete"
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het STATE-DERIVED scenario;",
                " $(length(lb.hets)) rows, c reads ",
                length(geos_chem_het_c_species(lb.hets)), " species) ...")
    elseif scenario isa Function
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het TIME-INTERPOLATED scenario;",
                " $(length(lb.hets)) rows, c reads ",
                length(geos_chem_het_c_species(lb.hets)), " species) ...")
    else
        println("solving $(DAYS) days with $SOLVER ($(MODE) photolysis, het constant scenario;",
                " $(length(lb.hets)) rows, c reads ",
                length(geos_chem_het_c_species(lb.hets)), " species) ...")
    end
    suffix = MODE == "diurnal" ? "box_states_diurnal" : "box_states"
    csv = joinpath(OUTDIR, SCEN == "zero" ? suffix * ".csv" : suffix * "_" * SCEN * ".csv")
    r = solve_and_write(lb; out_csv = csv,
                        watch = ["O3", "NO", "NO2", "OH", "HO2", "HO", "ISOP",
                                 "CH2O", "H2O2", "HNO3", "N2O5", "SO2", "SO4",
                                 "HMS", "PSO4AQ"],
                        u0 = u0, days = DAYS, temperature = T0,
                        solver_name = SOLVER, mode = MODE, jtable = jt,
                        het_layer = layer, positive_species = positive_guard)

    if timeline_io !== nothing
        # the solver may return control at t_end without a final callback
        # fire — emit the last tick from the final solution row so the grid
        # is exactly 0:60:t_end (5761 rows for the 4-day run)
        if kpp_last_t[] < T_END - 0.5
            GEOS_Chem_Het.kpp_dump_row!(timeline_io, kpp_last_t, r.t[end],
                          kpp_scen_at(r.t[end]), kpp_c(r.u[end, :]),
                          r.u[end, kpp_uidx["H2O"]] * kpp_X, kclds, mdl_kins[1])
        end
        close(timeline_io)
        @printf("  export: timeline %d rows (0:60:%d s) -> %s\n",
                round(Int, kpp_last_t[] ÷ 60.0) + 1, round(Int, T_END),
                joinpath(EXPORT_DIR, "timeline.csv"))
    end
end
