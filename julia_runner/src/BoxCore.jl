# BoxCore.jl — the reusable box-model core shared by julia_runner/wrf_box.jl (the CLI
# driver) and the MechBox persistent worker (webapp/worker/worker.jl).
#
# Extracted from wrf_box.jl (2026-10-29): mechanism load + lowering, initial
# condition construction, photolysis-table loading, the solve in both
# photolysis modes, and the state-CSV export.  The driver is the reference —
# the semantics here are exactly the driver's today; the driver keeps CLI
# parsing, OUTDIR, the handler-module include choice (GEOS_Chem_Gas for geoschem,
# WRF_Chem otherwise), the crosswalk staleness check, prints, and X_INIT (with
# the julia_runner/xinit_defaults.json override).  This module never prints on
# its own (worker context): diagnostics go to the caller; errors throw.  The
# opt-in driver helpers (print_summary) and write_csv print only when called.
#
#     include("BoxCore.jl"); using .BoxCore
#     lb  = load_and_lower(yaml; rate_handlers = geos_chem_gas_handlers(),
#                          photo_type = Photolysis)
#     yaml = find_mech_yaml(mech_name)                # mechanisms/<family>/<name>.yaml
#     jt  = load_jtable(data_dir, "diurnal", mech_name)
#     u0, dropped = build_u0(lb, xinit, c_air)         # xinit: mole fractions
#     r   = solve_run(lb; u0 = u0, days = 2.0, temperature = 298.0,
#                     solver_name = "rodas5p", mode = "diurnal", j_scale = 1.0,
#                     jtable = jt, progress = t -> println(t))
#     open(out, "w") do io; write_csv(io, r); end

module BoxCore

using ChemMechSim
using ModelingToolkit
using ModelingToolkit: getname, parameters, setp
using OrdinaryDiffEq
using SciMLBase
using Printf
using YAML

include("BoxState.jl")

export LoweredBox, BoxResult,
       load_and_lower, build_u0, load_jtable, load_solar, solve_run, write_csv,
       find_mech_yaml, print_summary,
       arg_or, flag_value, load_xinit, solve_and_write

# —— mechanism resolution ————————————————————————————————————————————————————

"""Resolve a bare mechanism name to `mechanisms/<family>/<name>.yaml` — the
family dirs are scanned in readdir order (stems are unique repo-wide, pinned
by tests/test_scenario.py's 34-YAML census).  The drivers' shared resolver
(wrf_box.jl / het_box.jl each carried a copy of this loop until 2026-11-01)."""
function find_mech_yaml(name::AbstractString;
                        families_dir = joinpath(@__DIR__, "..", "..", "mechanisms"))
    for d in readdir(families_dir)
        p = joinpath(families_dir, d, name * ".yaml")
        isfile(p) && return p
    end
    error("BoxCore: no mechanism $name.yaml under any mechanisms/<family>/")
end

"""Mechanism stem → photolysis-table filename suffix: the geoschem TUV-x
hosting family owns its own channel universe (`_geoschem` tables, shared
byte-identically by every geoschem freeze variant — both 14.5.0 and
14.8.0); every other mechanism shares the suite tables (empty suffix).
Single source for `load_jtable` and `load_solar` (was two identical local
`p_suffix` dicts until 2026-11-05)."""
const PHOTO_TABLE_SUFFIX = Dict{String,String}(
    "geoschem_fullchem_tuvx" => "_geoschem",
    "geoschem_fullchem_het" => "_geoschem",
    "geoschem_fullchem_tuvx_1480" => "_geoschem",
    "geoschem_fullchem_het_1480" => "_geoschem",
    "geoschem_fullchem_het_1480_unstripped" => "_geoschem")

# —— types ————————————————————————————————————————————————————————————————————

mutable struct BoxProblemCache
    inputs::Dict
    problem::Union{Nothing,SciMLBase.ODEProblem}
end

"""Lowered box system: a loaded mechanism plus its `:kinetic` ODESystem and the
indices the solve needs.  `photos` are `(j = j, kin = rx.kinetics)` named
tuples over wrf-photolysis reactions; `syms` the matching `k_{j}_A` parameter
symbols (default 0 verified); `hets` the same over heterogeneous uptake
reactions (empty unless `het_type` was given — the gc-het-uptake rows lower
through the law's own symbolic_rate extension, direction A step 2, so they
carry NO per-row parameter symbols here; the law's refresh layer resolves
its minted names through `pindex`); `carried` is filled by `build_u0` with
eliminated species whose initial abundance was moved onto an `M_eff_*` carrier
(mutable Set — safe to rebuild per run on a cached LoweredBox)."""
struct LoweredBox; mech; sys; pindex; Tparam; photos; syms; hets;
                  byname; sysnames::Set{String}; carried::Set{String}; skipped::Int
                  required_inputs::Vector{Symbol}
                  gas::GasLayout
                  template::Base.Lockable{BoxProblemCache}
end

function LoweredBox(mech, sys, pindex, Tparam, photos, syms, hets,
                    byname, sysnames, carried, skipped, required_inputs, gas)
    return LoweredBox(mech, sys, pindex, Tparam, photos, syms, hets,
                      byname, sysnames, carried, skipped, required_inputs, gas,
                      Base.Lockable(BoxProblemCache(Dict(), nothing)))
end

"""Solve output: `t[k]`/`names[j]` index `u::Matrix{Float64}` (rows = times,
columns = species in `unknowns(sys)` order)."""
struct BoxResult; t::Vector{Float64}; names::Vector{String}; u::Matrix{Float64}; end

# —— load + lower —————————————————————————————————————————————————————————————

"""Load a converted mechanism YAML and lower it to a kinetic ODESystem
(`BatchReactor(mech; mode = :kinetic, checks = false)` — checks=false: the MTK
unit validator cannot fold large atmospheric mechanisms in reasonable time,
same rationale as mcm_box.jl).  `rate_handlers` is the handler table of the
caller's rate module (GEOS_Chem_Gas.geos_chem_gas_handlers() — the gc-family
table: gc-* + wrf-photolysis only — or WRF_Chem.wrf_chem_handlers(); sessions
needing both families merge the two tables, e.g. webapp/worker/worker.jl);
`photo_type` the photolysis kinetics type
(Photolysis, from the preloaded shared module src/Photolysis.jl — module
PhotolysisCore), used to pick the photo reactions out of the
mechanism."""
function load_and_lower(yaml_path; rate_handlers, photo_type, het_type=nothing, volume=nothing)
    mech = load_mechanism(yaml_path; rate_type_handlers = rate_handlers)
    return lower_box(mech; photo_type, het_type, volume)
end

function lower_box(mech; photo_type, het_type=nothing, interfaces=nothing, required_inputs=Symbol[],
                   volume=nothing)
    if !isnothing(interfaces)
        interfaces.air.mech === mech || throw(ArgumentError("interface model uses another mechanism"))
        isempty(interfaces.indices) || throw(ArgumentError("box initialization requires gas-only states"))
    end
    replaced = isnothing(interfaces) ? Dict{Int,Symbol}() : interfaces.replaced

    photos = [(j = j, kin = rx.kinetics) for (j, rx) in enumerate(mech.reactions)
              if !haskey(replaced, j) && rx.kinetics isa photo_type]

    r = isnothing(interfaces) ?
        BatchReactor(mech; mode=:kinetic, checks=false, volume_options(volume)...) : interfaces
    sys = extract_system(r)
    ps = parameters(sys)
    pindex = Dict(String(getname(p)) => p for p in ps)
    # T is a parameter only when some law needs it (gas Arrhenius laws do;
    # GEOS_Chem_HetUptake's resistor does since direction A step 2).
    Tparam = get(pindex, "T", nothing)
    phase = isnothing(interfaces) ? Symbol(mech.gas_id) : interfaces.air.id
    gas = gas_layout(sys, mech, phase, volume)
    sysnames = Set(gas.names)
    skipped = count(sp -> String(sp.name) ∉ sysnames, mech.species)
    byname = Dict(zip(gas.names, unknowns(sys)))

    # Photolysis parameter symbols: k_{j}_A, verified against the handler
    # default of 0 (no J data lives in the KPP tree; the table supplies values).
    syms = Any[]
    for ph in photos
        name = "k_$(ph.j)_A"
        haskey(pindex, name) ||
            error("BoxCore: no parameter $name — reaction/parameter index contract broke")
        sym = pindex[name]
        iszero(ModelingToolkit.getdefault(sym)) ||
            error("BoxCore: $name default should be 0 (no J data in KPP), got ",
                  ModelingToolkit.getdefault(sym))
        push!(syms, sym)
    end

    # Heterogeneous uptake rows (optional; Gap 2 / direction A step 2): the
    # law lowers through its own symbolic_rate extension (GEOS_Chem_Gas-style),
    # so there is no shared k_{j}_A contract here — the law module's refresh
    # layer (solve_run's `het_layer`, e.g. GEOS_Chem_Het.geos_chem_het_layer)
    # resolves its minted parameter names through pindex itself.
    hets = Any[]
    if het_type !== nothing
        for (j, rx) in enumerate(mech.reactions)
            haskey(replaced, j) && continue
            rx.kinetics isa het_type || continue
            push!(hets, (j = j, kin = rx.kinetics,
                         order = sum(values(rx.reactants))))
        end
    end

    return LoweredBox(mech, sys, pindex, Tparam, photos, syms, hets,
                      byname, sysnames, Set{String}(), skipped, required_inputs, gas)
end

# —— initial conditions ———————————————————————————————————————————————————————

"""Build the full explicit u0 (mol/m3) over the species that SURVIVED
mtkcompile, from mole-fraction `xinit` scaled by `c_air` (total air).  Returns
`(u0, dropped_keys)`:

  * unlisted species start at exactly 0.0 (a FULL u0 is mandatory — partial u0
    leaves arbitrary values, see mcm_box.jl);
  * eliminated placeholder species with no reactions are structurally gone —
    their initial value is irrelevant;
  * `M_eff_*` carrier unknowns left by hidden catalyst rows acquire NONZERO
    system-default initials from the lowering (e.g. saprc's M_eff_175 defaulted
    to 0.25 mol/m3, a phantom 6100-ppb PROD2 reservoir feeding HO2/RO2_R/HCHO
    at ~1e11/s) — zeroed explicitly;
  * ...EXCEPT carriers that ARE eliminated mechanism species: a pure-bath inert
    (historically geoschem's N2) is eliminated into a one-to-one carrier
    unknown observed as N2(t) ~ M_eff_j(t); its initial abundance is put back
    onto the carrier (only a single-unknown RHS is accepted), and the species
    name is recorded in `lb.carried`;
  * `dropped_keys` are the xinit keys matching no surviving/carried species
    (the driver warns over them; the worker reports them)."""
function build_u0(lb::LoweredBox, xinit::Dict{String,Float64}, c_air::Float64)
    sysnames = lb.sysnames
    declared = Set(sp.name for sp in lb.mech.species)
    u0 = Dict(nm => (nm in declared ? get(xinit, nm, 0.0) * c_air : 0.0) for nm in sysnames)
    empty!(lb.carried)
    if lb.skipped > 0
        carriers = setdiff(sysnames, declared)
        for eq in ModelingToolkit.observed(lb.sys)
            sp_name = string(getname(eq.lhs))
            sp_name in declared && sp_name ∉ sysnames || continue
            rhs_vars = string.(getname.(Symbolics.get_variables(eq.rhs)))
            length(rhs_vars) == 1 && only(rhs_vars) in carriers || continue
            v = get(xinit, sp_name, 0.0)
            iszero(v) && continue
            u0[rhs_vars[1]] = v * c_air
            push!(lb.carried, sp_name)
        end
    end
    dropped = sort!(String[k for k in keys(xinit)
                           if !(k in sysnames) && !(k in lb.carried)])
    return u0, dropped
end

# —— photolysis table ——————————————————————————————————————————————————————————

"""Load the TUV-x photolysis CSV for `mode` ("frozen" -> the single-row noon
snapshot; "diurnal" -> the hourly multi-day table) from the runner's data dir
(`julia_runner/data`).  One CSV schema for both; mechanisms with their own
TUV-x hosting (own channel universe) get a table suffix; every other
mechanism shares the suite tables byte-identically."""
function load_jtable(data_dir, mode::String, mech_name::String)
    mode in ("frozen", "diurnal") ||
        error("BoxCore: mode must be frozen|diurnal, got '$mode'")
    psuf = get(PHOTO_TABLE_SUFFIX, mech_name, "")
    pfile = joinpath(data_dir,
                     mode == "frozen" ? "photolysis_j$(psuf).csv" :
                                        "photolysis_j_diurnal$(psuf).csv")
    isfile(pfile) ||
        error("BoxCore: no photolysis table at $pfile — run scripts/tuv_photolysis.py first")
    plines = filter(!isempty, readlines(pfile))
    pchans = String.(strip.(split(replace(first(plines), "t_s," => ""), ",")))
    pcol = Dict(c => i for (i, c) in enumerate(pchans))
    ptimes = Float64[]
    pvals = Vector{Vector{Float64}}()
    for ln in plines[2:end]
        f = split(ln, ",")
        push!(ptimes, parse(Float64, f[1]))
        # pcol is 1-based over pchans (t_s already stripped from the header), but
        # f still carries t_s at position 1 — shift by one to reach the channel.
        push!(pvals, [parse(Float64, f[pcol[c] + 1]) for c in pchans])
    end
    isempty(pvals) && error("BoxCore: empty photolysis table at $pfile")
    return (ptimes = ptimes, pvals = pvals, pchans = pchans, pcol = pcol)
end

"""Load the TUV-x solar-geometry sidecar (same generation run as the J table,
same node grid) and return a `t -> suncos` closure — linear interpolation
between nodes with clamped ends, the EXACT interpolation `solve_run`'s
diurnal photolysis callback applies to J, so a scenario SUNCOS derived here
shares the sun of the photolysis.  Single-node (frozen) tables give a
constant.  `suncos = cos(apparent_zenith)` — night (zenith > 90°) is
negative."""
function load_solar(data_dir, mode::String, mech_name::String)
    mode in ("frozen", "diurnal") ||
        error("BoxCore: mode must be frozen|diurnal, got '$mode'")
    psuf = get(PHOTO_TABLE_SUFFIX, mech_name, "")
    sfile = joinpath(data_dir,
                     mode == "frozen" ? "photolysis_solar$(psuf).csv" :
                                        "photolysis_solar_diurnal$(psuf).csv")
    isfile(sfile) ||
        error("BoxCore: no solar sidecar at $sfile — regenerate the TUV-x tables")
    cols = strip.(split(readlines(sfile)[1], ","))
    zi = findfirst(==("apparent_zenith_deg"), cols)
    zi === nothing &&
        error("BoxCore: $sfile has no apparent_zenith_deg column")
    times = Float64[]
    zen = Float64[]
    for ln in filter(!isempty, readlines(sfile))[2:end]
        f = split(ln, ",")
        push!(times, parse(Float64, f[1]))
        push!(zen, parse(Float64, f[zi]))
    end
    isempty(zen) && error("BoxCore: empty solar sidecar at $sfile")
    dt = length(times) > 1 ? times[2] - times[1] : 1.0
    return function (t::Float64)
        lo = clamp(Int(floor(t / dt)) + 1, 1, max(length(times) - 1, 1))
        frac = length(times) > 1 ? clamp((t - times[lo]) / dt, 0.0, 1.0) : 0.0
        z = (1 - frac) * zen[lo] + frac * zen[min(lo + 1, end)]
        return cosd(z)
    end
end

# —— solve ————————————————————————————————————————————————————————————————————

function box_problem(lb, op, tspan)
    if !all(v -> v isa Float64, values(op))
        return SciMLBase.ODEProblem(lb.sys, op, tspan)
    end
    template = lock(lb.template) do cache
        if isnothing(cache.problem) || !isequal(cache.inputs, op)
            inputs = copy(op)
            cache.problem = SciMLBase.ODEProblem(lb.sys, op, tspan)
            cache.inputs = inputs
        end
        cache.problem
    end
    # Numeric remake retains MTK's original operating point. Only the horizon can vary.
    return SciMLBase.remake(template; u0=copy(template.u0), p=copy(template.p), tspan)
end

"""Solve the box.  Semantics are the driver's exactly:

  * `temperature` sets the T parameter; `days * 86400` is the horizon;
  * frozen — each wrf-photolysis k_{j}_A is set ONCE from table row 1 as
    `min(cap, j_scale·Σ scale·J)`, saveat 1800;
  * diurnal — all J parameters start at 0 (t = 0 UTC is midnight in the table)
    and a DiscreteCallback on a 60 s grid linearly interpolates the hourly
    table between nodes (zero-order hold made NO/NO2 jump at hour marks),
    saveat 600;
  * het layer (optional): `het_layer` is the refresh protocol BUILT BY THE
    LAW MODULE (e.g. `GEOS_Chem_Het.geos_chem_het_layer(lb; scenario, dt)`) — a
    `(init, cb, tstops)` triple BoxCore applies mechanically: `init(u0)`
    pairs once at t=0, the `cb` DiscreteCallback on the law's dt grid,
    `tstops(t_end)` merged into the solve's forced stops.  BoxCore stays
    mechanism-generic (it never imports the law module); the rate
    arithmetic, unit fold k·X^(order−1) and zero-order-hold semantics are
    the law's to own.  No `het_layer` → het parameters keep their default 0
    (the documented zero-perturbation mode: identical dynamics to the
    gas-only freeze);
  * `progress` (optional) is called with the integrator time every hour
    (save_positions=(false,false), no state touched — numerics identical);
  * `positive_species` (optional, fix ④): a collection of species NAMES the
    integrator is asked to keep non-negative — an `isoutofdomain` rejection
    scoped to those species' resolved indices (byname).  Purpose: the
    fix-④ UNSTRIPPED freeze keeps the sea-salt reservoirs (SALAAL/SALCAL/
    SALACL/SALCCL/BrSALA/BrSALC) INSIDE the ODE as state educts, and their
    stiff fuel-out transition (the kIIR1Ltd educt floor at cE→1⁺, then a
    hard off below 1) lets a stiff solver step slightly past zero; the
    guard rejects those steps (step shrink) instead of aborting.  Scoped by
    name: SO2 legitimately ends NEGATIVE in the deplete scenario (it is
    consumed past its seed through the ÷[SO2] compensation rows), so a
    global guard aborts rodas5p — the deplete driver passes exactly the 6
    reservoirs.  `nothing` (default) = no guard — numerics identical;
  * solver-name dispatch: rodas5p|fbdf|qndf|rosenbrock23|tsit5;
  * throws on an unknown channel, unknown solver, het wiring mismatch, or a
    failed retcode.

Returns a `BoxResult` (rows = saveat times, columns = species in
`unknowns(sys)` order)."""
function solve_run(lb; u0, days, temperature, solver_name, mode, j_scale, jtable,
                   progress::Union{Function,Nothing} = nothing,
                   het_layer = nothing,
                   reltol=1e-6, abstol=1e-12, saveat=mode == "diurnal" ? 600.0 : 1800.0,
                   positive_species = nothing)
    mode in ("frozen", "diurnal") ||
        error("BoxCore: mode must be frozen|diurnal, got '$mode'")
    sys, photos, syms = lb.sys, lb.photos, lb.syms
    (; ptimes, pvals, pchans, pcol) = jtable
    t_end = days * 86400.0

    missing_ch = String[]
    for ph in photos, (ch, _) in ph.kin.channels
        haskey(pcol, ch) || push!(missing_ch, ch)
    end
    isempty(missing_ch) ||
        error("BoxCore: no TUV-x J value for channels: ", join(unique(missing_ch), ", "))

    # photon scaling helper: k_{j}_A = min(cap, j_scale·Σ scale·J_channel)
    _jval(ph, chanval) = begin
        jv = 0.0
        for (ch, scale) in ph.kin.channels
            jv += scale * chanval(ch)
        end
        jv = j_scale * jv
        isnan(ph.kin.cap) ? jv : min(jv, ph.kin.cap)
    end

    # Het layer guard: layer without rows = wiring mismatch; rows without a
    # layer = the documented zero-perturbation mode (params stay at 0).
    if het_layer !== nothing
        hasproperty(het_layer, :owner) && het_layer.owner !== sys &&
            throw(ArgumentError("interface refresh layer belongs to a different system"))
        hasproperty(het_layer, :temperature) && het_layer.temperature != temperature &&
            throw(ArgumentError("interface and gas temperatures differ"))
        isempty(lb.hets) && isempty(lb.required_inputs) &&
            error("BoxCore: het_layer given but the mechanism has no het ",
                  "rows — load with het_type")
    end

    initial = initial_pairs(lb, u0)
    abstol isa AbstractVector && length(abstol) != length(initial) &&
        throw(DimensionMismatch("abstol must follow the box state order"))
    pairs = Any[]
    lb.Tparam === nothing || push!(pairs, lb.Tparam => temperature)
    if het_layer !== nothing
        # Initial application at t=0 comes from the layer itself (the
        # DiscreteCallback first fires at the END of the first dt step, so
        # without it the first interval would run at the default k=0 — a
        # one-step decay lag).
        append!(pairs, het_layer.init(u0))
    end
    if !isempty(lb.required_inputs)
        bound = getname.(first.(pairs))
        allunique(bound) && issubset(lb.required_inputs, Set(bound)) ||
            throw(ArgumentError("bind all interface inputs once or load the box with uptake disabled"))
    end
    if mode == "frozen"
        for (i, ph) in enumerate(photos)
            push!(pairs, syms[i] => _jval(ph, ch -> pvals[1][pcol[ch]]))
        end
    end

    # positivity guard (fix ④): scoped isoutofdomain over the RESOLVED state
    # indices of the named species (unknowns(sys) order — the same indexing
    # the het layer's callback reads).  () when not requested → the solve
    # calls below splat nothing and stay numerically identical.
    pos_kw = if positive_species === nothing
        ()
    else
        uidx = lb.gas.index
        idxs = Int[]
        for nm in positive_species
            haskey(uidx, nm) ||
                error("BoxCore: positive_species name \"", nm,
                      "\" is not a state variable of the system")
            push!(idxs, uidx[nm])
        end
        guard = (u, p, t) -> any(<(0.0), @view u[idxs])
        (isoutofdomain = guard,)
    end
    allpairs = vcat(initial, pairs)
    abstol = raw_state(lb.gas, abstol)
    prob = box_problem(lb, Dict(allpairs), (0.0, t_end))
    solver = solver_name == "fbdf" ? FBDF() :
             solver_name == "qndf" ? QNDF() :
             solver_name == "rosenbrock23" ? Rosenbrock23() :
             solver_name == "tsit5" ? Tsit5() :
             solver_name == "rodas5p" ? Rodas5P() :
             error("BoxCore: unknown solver '$solver_name' (rodas5p|fbdf|qndf|rosenbrock23|tsit5)")

    # hourly progress callback (both modes); never touches state or saves
    cb_progress = progress === nothing ? nothing :
                  DiscreteCallback((u, t, integ) -> iszero(mod(t, 3600.0)),
                                   integ -> (progress(integ.t); nothing);
                                   save_positions = (false, false))

    # Het update callback (both modes): the law module's layer owns the
    # refresh (rate arithmetic, unit fold, scenario evaluation, grid).
    het_cbs = ()
    het_tstops = Float64[]
    if het_layer !== nothing
        het_cbs = (het_layer.cb,)
        het_tstops = het_layer.tstops(t_end)
    end

    local sol
    if mode == "diurnal"
        # The TUV-x table is hourly; drive J continuously: linear interpolation
        # between table nodes, refreshed on a 60 s callback grid (kinks at
        # one-minute scale are invisible against the 600 s saveat).
        dt_step = ptimes[2] - ptimes[1]
        fine_step = 60.0
        ksetters = [setp(sys, sym) for sym in syms]
        apply_photolysis!(integ) = begin
            lo = clamp(Int(floor(integ.t / dt_step)) + 1, 1, length(ptimes) - 1)
            frac = clamp((integ.t - ptimes[lo]) / dt_step, 0.0, 1.0)
            v_lo, v_hi = pvals[lo], pvals[lo + 1]
            @inbounds for (i, ph) in enumerate(photos)
                jv = 0.0
                for (ch, scale) in ph.kin.channels
                    jv += scale * ((1 - frac) * v_lo[pcol[ch]] + frac * v_hi[pcol[ch]])
                end
                jv = j_scale * jv
                isnan(ph.kin.cap) || (jv = min(jv, ph.kin.cap))
                ksetters[i](integ, jv)
            end
            return nothing
        end
        cb_photo = DiscreteCallback((u, t, integ) -> iszero(mod(t, fine_step)),
                                    apply_photolysis!; save_positions = (false, false))
        cbs = cb_progress === nothing ? (cb_photo, het_cbs...) :
                                        (cb_photo, cb_progress, het_cbs...)
        tstops = sort!(unique!(vcat(collect(0.0:fine_step:t_end), het_tstops)))
        sol = solve(prob, solver; reltol, abstol, saveat, maxiters = 10^7,
                    callback = CallbackSet(cbs...), tstops = tstops, pos_kw...)
    elseif cb_progress === nothing && het_layer === nothing
        sol = solve(prob, solver; reltol, abstol, saveat, maxiters = 10^7, pos_kw...)
    else
        # frozen + (progress and/or het): forced stops so the periodic
        # conditions can hit (the frozen solve itself has none otherwise)
        tstops = sort!(unique!(vcat(collect(0.0:3600.0:t_end), het_tstops)))
        cbs = cb_progress === nothing ? het_cbs : (cb_progress, het_cbs...)
        sol = solve(prob, solver; reltol, abstol, saveat, maxiters = 10^7,
                    callback = CallbackSet(cbs...), tstops = tstops, pos_kw...)
    end
    SciMLBase.successful_retcode(sol) || error("BoxCore: solve failed: ", sol.retcode)

    names = copy(lb.gas.names)
    u = Matrix{Float64}(undef, length(sol.t), length(names))
    for k in eachindex(sol.t)
        for i in eachindex(names)
            u[k, i] = lb.gas(sol.u[k], i)
        end
    end
    return BoxResult(Vector{Float64}(sol.t), names, u)
end

# —— export ————————————————————————————————————————————————————————————————————

"""Print the driver summary table (molec/cm³ at t=0 / t=24h / t=end for the
`watch` species present in `r.names`).  The exact block wrf_box.jl and
het_box.jl each carried a copy of; stdout only — never called by the
worker."""
function print_summary(r::BoxResult; watch, t_end::Float64)
    sidx = Dict(name => i for (i, name) in enumerate(r.names))
    conc_to_molec(x) = x * 6.02214076e17          # mol/m³ → molec/cm³
    println("\n—— box summary (molec/cm³) ——")
    println(rpad("species", 10), rpad("t=0", 12), rpad("t=24h", 12), rpad("t=end", 12))
    for name in intersect(watch, collect(keys(sidx)))
        v = [conc_to_molec(r.u[row, sidx[name]])
             for row in (1, something(findfirst(>=(min(86400.0, t_end)), r.t),
                                      lastindex(r.t)), lastindex(r.t))]
        println(rpad(name, 10), rpad(@sprintf("%.3e", v[1]), 12),
                rpad(@sprintf("%.3e", v[2]), 12), rpad(@sprintf("%.3e", v[3]), 12))
    end
    return nothing
end

"""Write the state CSV in the wrf_box.jl format: header `t_s,<species...>` in
`unknowns(sys)` order, then one row per saved time — `%.1f` seconds, `%.6e`
mol/m3 (multiply by 6.02214076e17 for molec/cm3)."""
function write_csv(io::IO, r::BoxResult)
    println(io, "t_s,", join(r.names, ","))
    for (k, t) in enumerate(r.t)
        vals = String[@sprintf("%.6e", v) for v in @view r.u[k, :]]
        println(io, @sprintf("%.1f", t), ",", join(vals, ","))
    end
    return nothing
end

# —— driver orchestration helpers (law-free) ————————————————————————————————————
# Extracted from the box drivers (2026-11-05 driver refactor, spec §3/§4):
# pure compositions of the functions above — no law-module import, no new
# semantics; the webapp worker and boxcore_fidelity only ever see additions.

"""Positional-ARGS accessor: `args[i]` when present, else `default`.  A small
helper, not a framework — every driver's positional parameter table stays
explicitly parsed at its call site (was the drivers' inline
`length(ARGS) >= k ? ARGS[k] : ...` forms until 2026-11-05)."""
arg_or(args::Vector{String}, i::Int, default) = i <= length(args) ? args[i] : default

"""Value of the argument following `flag` in `args`; `nothing` when the flag is
absent, an error when the flag is the last argument (it needs a value).
Consumed by het_box's `--export-scenario <dir>` (was driver-local parsing
until 2026-11-05)."""
function flag_value(args::Vector{String}, flag::String)
    i = findfirst(==(flag), args)
    i === nothing && return nothing
    i == lastindex(args) &&
        error("BoxCore: flag '", flag, "' must be followed by a value")
    return args[i + 1]
end

"""Initial conditions for `mech` from `julia_runner/data/xinit_defaults.json`
(the externalized defaults artifact — the same file both drivers read): on a
hit the entry is coerced to `Dict{String,Float64}` and, when `verbose`, the
provenance line `  X_INIT from xinit_defaults.json [<key>]` is printed.  Every
miss path — file absent, document not a mapping, resolved key absent or not a
mapping — returns `default`, the caller's pre-parsed built-in dict.  `fallback`
parameterizes the two drivers' intentionally DIFFERENT key rules (behavior
preserved, not unified): het_box passes `fallback = "geoschem_fullchem_tuvx"`
(the het freezes share the gas freeze's species set — unconditional key
fallback, the het_box.jl:203 rule), wrf_box passes `nothing` from its WRF
branch and the tuvx literal only from its GC_HOSTED branch (was driver-local
in wrf_box.jl + het_box.jl until 2026-11-05)."""
function load_xinit(mech::AbstractString;
                    default::Dict{String,Float64},
                    fallback::Union{String,Nothing} = nothing,
                    verbose::Bool = true)::Dict{String,Float64}
    json = joinpath(@__DIR__, "..", "data", "xinit_defaults.json")
    isfile(json) || return default
    jdoc = YAML.load(read(json, String))
    jdoc isa Dict || return default
    key = (fallback !== nothing && !haskey(jdoc, mech)) ? fallback : mech
    (haskey(jdoc, key) && jdoc[key] isa Dict) || return default
    xinit = Dict{String,Float64}(String(k) => Float64(v) for (k, v) in jdoc[key])
    verbose && println("  X_INIT from ", basename(json), " [$key]")
    return xinit
end

"""Solve and export in one call — the tail skeleton wrf_box.jl and het_box.jl
each carried (was driver-local until 2026-11-05): a timed `solve_run`, the
`  solved in %.1f s` line, `print_summary` over the driver's `watch` list,
`write_csv` to `out_csv`, and the closing `  states written to <csv>` line.
Kwargs are the union of the two drivers' current `solve_run` calls with
defaults aligned one-to-one (`j_scale = 1.0`, `progress = nothing`, and the
het-only `het_layer`/`positive_species`, both `nothing` here); nothing is
reinterpreted — every kwarg is forwarded verbatim.  Returns the `BoxResult`
(the drivers read it in their post-solve blocks)."""
function solve_and_write(lb; out_csv, watch,
                         u0, days, temperature, solver_name, mode, jtable,
                         j_scale = 1.0, progress::Union{Function,Nothing} = nothing,
                         het_layer = nothing, positive_species = nothing)
    t_sol = @elapsed r = solve_run(lb; u0 = u0, days = days,
                                   temperature = temperature,
                                   solver_name = solver_name, mode = mode,
                                   j_scale = j_scale, jtable = jtable,
                                   progress = progress, het_layer = het_layer,
                                   positive_species = positive_species)
    @printf("  solved in %.1f s\n", t_sol)
    print_summary(r; watch = watch, t_end = days * 86400.0)
    open(out_csv, "w") do io
        write_csv(io, r)
    end
    println("\nstates written to ", out_csv)
    return r
end

end # module BoxCore
