# BoxCore.jl — the reusable box-model core shared by julia/wrf_box.jl (the CLI
# driver) and the MechBox persistent worker (webapp/worker/worker.jl).
#
# Extracted from wrf_box.jl (2026-10-29): mechanism load + lowering, initial
# condition construction, photolysis-table loading, the solve in both
# photolysis modes, and the state-CSV export.  The driver is the reference —
# the semantics here are exactly the driver's today; the driver keeps CLI
# parsing, OUTDIR, the handler-module include choice (GeosRates for geoschem,
# WrfRates otherwise), the crosswalk staleness check, prints, and X_INIT (with
# the julia/xinit_defaults.json override).  This module never prints (worker
# context): diagnostics go to the caller; errors throw.
#
#     include("BoxCore.jl"); using .BoxCore
#     lb  = load_and_lower(yaml; rate_handlers = geos_rate_handlers(),
#                          photo_type = WrfPhotolysis)
#     jt  = load_jtable(julia_dir, "diurnal", mech_name)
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

export LoweredBox, BoxResult,
       load_and_lower, build_u0, load_jtable, load_solar, solve_run, write_csv

# —— types ————————————————————————————————————————————————————————————————————

"""Lowered box system: a loaded mechanism plus its `:kinetic` ODESystem and the
indices the solve needs.  `photos` are `(j = j, kin = rx.kinetics)` named
tuples over wrf-photolysis reactions; `syms` the matching `k_{j}_A` parameter
symbols (default 0 verified); `hets`/`hetsyms` the same over heterogeneous
uptake reactions (empty unless `het_type` was given — the gc-het-uptake layer,
Gap 2); `carried` is filled by `build_u0` with
eliminated species whose initial abundance was moved onto an `M_eff_*` carrier
(mutable Set — safe to rebuild per run on a cached LoweredBox)."""
struct LoweredBox; mech; sys; pindex; Tparam; photos; syms; hets; hetsyms;
                  byname; sysnames::Set{String}; carried::Set{String}; skipped::Int; end

"""Solve output: `t[k]`/`names[j]` index `u::Matrix{Float64}` (rows = times,
columns = species in `unknowns(sys)` order)."""
struct BoxResult; t::Vector{Float64}; names::Vector{String}; u::Matrix{Float64}; end

# —— load + lower —————————————————————————————————————————————————————————————

"""Load a converted mechanism YAML and lower it to a kinetic ODESystem
(`BatchReactor(mech; mode = :kinetic, checks = false)` — checks=false: the MTK
unit validator cannot fold large atmospheric mechanisms in reasonable time,
same rationale as mcm_box.jl).  `rate_handlers` is the handler table of the
caller's rate module (GeosRates.geos_rate_handlers() — the superset host — or
WrfRates.wrf_rate_handlers()); `photo_type` the photolysis kinetics type of
that same module (WrfPhotolysis), used to pick the photo reactions out of the
mechanism."""
function load_and_lower(yaml_path; rate_handlers, photo_type, het_type = nothing)
    mech = load_mechanism(yaml_path; rate_type_handlers = rate_handlers)

    photos = [(j = j, kin = rx.kinetics) for (j, rx) in enumerate(mech.reactions)
              if rx.kinetics isa photo_type]

    r = BatchReactor(mech; mode = :kinetic, checks = false)
    sys = extract_system(r)
    ps = parameters(sys)
    pindex = Dict(String(getname(p)) => p for p in ps)
    # T is a parameter only when some law needs it; a purely a-parameterized
    # mechanism (e.g. the 2-row het analytic fixture) legitimately has none.
    Tparam = get(pindex, "T", nothing)
    sysnames = Set(String.(getname.(unknowns(sys))))
    skipped = count(sp -> String(sp.name) ∉ sysnames, mech.species)
    byname = Dict(String(getname(u)) => u for u in unknowns(sys))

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

    # Heterogeneous uptake layer (optional; Gap 2): same materialization
    # contract as photolysis — one default-0 k_{j}_A per row, values written
    # per step by the driver's callback (solve_run; het_kfun/scenario).
    hets = Any[]
    hetsyms = Any[]
    if het_type !== nothing
        for (j, rx) in enumerate(mech.reactions)
            rx.kinetics isa het_type || continue
            name = "k_$(j)_A"
            haskey(pindex, name) ||
                error("BoxCore: no parameter $name — het row/parameter contract broke")
            sym = pindex[name]
            iszero(ModelingToolkit.getdefault(sym)) ||
                error("BoxCore: $name default should be 0 (het), got ",
                      ModelingToolkit.getdefault(sym))
            push!(hets, (j = j, kin = rx.kinetics,
                         order = sum(values(rx.reactants))))
            push!(hetsyms, sym)
        end
    end

    return LoweredBox(mech, sys, pindex, Tparam, photos, syms, hets, hetsyms,
                      byname, sysnames, Set{String}(), skipped)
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
    u0 = Dict{String,Float64}(String(sp.name) => get(xinit, String(sp.name), 0.0) * c_air
                              for sp in lb.mech.species if String(sp.name) in sysnames)
    for nm in sysnames
        startswith(nm, "M_eff_") && (u0[nm] = 0.0)
    end
    empty!(lb.carried)
    if lb.skipped > 0
        for eq in ModelingToolkit.observed(lb.sys)
            lhs = string(getname(eq.lhs))
            startswith(lhs, "M_eff_") && continue
            rhs_vars = string.(getname.(Symbolics.get_variables(eq.rhs)))
            (length(rhs_vars) == 1 && rhs_vars[1] in sysnames &&
             startswith(rhs_vars[1], "M_eff_")) || continue
            sp_name = lhs
            sp_name in sysnames && continue          # not an eliminated species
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
snapshot; "diurnal" -> the hourly multi-day table).  One CSV schema for both;
mechanisms with their own TUV-x hosting (own channel universe) get a table
suffix; every other mechanism shares the suite tables byte-identically."""
function load_jtable(julia_dir, mode::String, mech_name::String)
    mode in ("frozen", "diurnal") ||
        error("BoxCore: mode must be frozen|diurnal, got '$mode'")
    p_suffix = Dict{String,String}("geoschem_fullchem_tuvx" => "_geoschem",
                                   "geoschem_fullchem_het" => "_geoschem")
    psuf = get(p_suffix, mech_name, "")
    pfile = joinpath(julia_dir,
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
function load_solar(julia_dir, mode::String, mech_name::String)
    mode in ("frozen", "diurnal") ||
        error("BoxCore: mode must be frozen|diurnal, got '$mode'")
    p_suffix = Dict{String,String}("geoschem_fullchem_tuvx" => "_geoschem",
                                   "geoschem_fullchem_het" => "_geoschem")
    psuf = get(p_suffix, mech_name, "")
    sfile = joinpath(julia_dir,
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

"""Solve the box.  Semantics are the driver's exactly:

  * `temperature` sets the T parameter; `days * 86400` is the horizon;
  * frozen — each wrf-photolysis k_{j}_A is set ONCE from table row 1 as
    `min(cap, j_scale·Σ scale·J)`, saveat 1800;
  * diurnal — all J parameters start at 0 (t = 0 UTC is midnight in the table)
    and a DiscreteCallback on a 60 s grid linearly interpolates the hourly
    table between nodes (zero-order hold made NO/NO2 jump at hour marks),
    saveat 600;
  * het layer (optional, Gap 2): with `het_scenario` given and `lb.hets`
    nonempty, the k_{j}_A are applied once at t=0 from u0 and then
    recomputed by a DiscreteCallback on the `het_dt` grid as
    `het_kfun(kin, het_scenario, c) · X^(order−1)` where `c` maps the names
    in `het_cspecies` to state concentrations [molec/cm³] (u [mol/m³] × X;
    missing/eliminated species read as 0) and X = 6.02214076e17 — the
    CGS↔SI factor of the geos_het_k contract.  (The explicit t=0 pass exists
    because the callback first fires at the end of the first grid step; the
    rates are zero-order-held between ticks.)  `het_scenario` may instead be
    a Function `t -> scenario` — time-interpolated scenario, evaluated at
    t=0 and once per tick (diurnal SUNCOS/RELHUM; `load_solar` supplies a
    photolysis-consistent `t -> suncos`).  No `het_scenario` → het
    parameters keep their default 0 (the documented zero-perturbation mode:
    identical dynamics to the gas-only freeze);
  * `progress` (optional) is called with the integrator time every hour
    (save_positions=(false,false), no state touched — numerics identical);
  * solver-name dispatch: rodas5p|fbdf|qndf|rosenbrock23|tsit5;
  * throws on an unknown channel, unknown solver, het wiring mismatch, or a
    failed retcode.

Returns a `BoxResult` (rows = saveat times, columns = species in
`unknowns(sys)` order)."""
function solve_run(lb; u0, days, temperature, solver_name, mode, j_scale, jtable,
                   progress::Union{Function,Nothing} = nothing,
                   het_scenario = nothing, het_kfun = nothing,
                   het_cspecies::Vector{String} = String[],
                   het_dt::Float64 = 60.0)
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

    # Het layer guard: scenario without rows = wiring mismatch; rows without
    # scenario = the documented zero-perturbation mode (params stay at 0).
    # het_scenario may be a scenario object (constant) or a Function
    # t -> scenario (time-interpolated: evaluated at t=0 and once per tick).
    het_active = het_scenario !== nothing
    if het_active
        isempty(lb.hets) &&
            error("BoxCore: het_scenario given but the mechanism has no het ",
                  "rows — load with het_type")
        het_kfun === nothing &&
            error("BoxCore: het_scenario needs het_kfun ",
                  "(e.g. GeosHetRates.geos_het_k)")
    end
    scen_at = het_active && het_scenario isa Function ?
              het_scenario : (_ -> het_scenario)

    pairs = Any[]
    lb.Tparam === nothing || push!(pairs, lb.Tparam => temperature)
    if het_active
        # Initial application at t=0: the DiscreteCallback first fires at the
        # END of the first het_dt step, so without this the first interval
        # would run at the default k=0 — a one-step decay lag (photolysis has
        # the same first-fire lag, but every TUV-x table starts at night where
        # J≈0; het uptake runs day and night and needs the explicit t=0 value).
        XA0 = 6.02214076e17      # mol/m³ -> molec/cm³; k·XA^(order−1) -> SI
        c0 = Dict{String,Float64}(nm => u0[nm] * XA0
                                   for nm in het_cspecies if haskey(u0, nm))
        sc0 = scen_at(0.0)
        for (i, h) in enumerate(lb.hets)
            push!(pairs, lb.hetsyms[i] =>
                       het_kfun(h.kin, sc0, c0) * XA0^(h.order - 1))
        end
    end
    if mode == "frozen"
        for (i, ph) in enumerate(photos)
            push!(pairs, syms[i] => _jval(ph, ch -> pvals[1][pcol[ch]]))
        end
    end

    byname = lb.byname
    allpairs = vcat([byname[k] => v for (k, v) in u0], pairs)
    prob = SciMLBase.ODEProblem(sys, Dict(allpairs), (0.0, t_end))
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

    # Het update callback (both modes): recomputes every het k_{j}_A on the
    # het_dt grid from the state (molec/cm³) + the caller's scenario.
    het_cbs = ()
    het_tstops = Float64[]
    if het_active
        XA = 6.02214076e17          # mol/m³ -> molec/cm³; k·XA^(order−1) -> SI
        uidx = Dict(String(getname(u)) => i for (i, u) in enumerate(unknowns(sys)))
        hsetters = [setp(sys, sym) for sym in lb.hetsyms]
        kfun, hets = het_kfun, lb.hets
        apply_het!(integ) = begin
            c = Dict{String,Float64}(nm => integ.u[uidx[nm]] * XA
                                      for nm in het_cspecies if haskey(uidx, nm))
            sc = scen_at(integ.t)     # once per tick — time-interpolated scenario
            @inbounds for (i, h) in enumerate(hets)
                hsetters[i](integ, kfun(h.kin, sc, c) * XA^(h.order - 1))
            end
            return nothing
        end
        het_cbs = (DiscreteCallback((u, t, integ) -> iszero(mod(t, het_dt)),
                                    apply_het!; save_positions = (false, false)),)
        het_tstops = collect(0.0:het_dt:t_end)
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
        sol = solve(prob, solver; reltol = 1e-6, abstol = 1e-12,
                    saveat = 600.0, maxiters = 10^7,
                    callback = CallbackSet(cbs...), tstops = tstops)
    elseif cb_progress === nothing && !het_active
        sol = solve(prob, solver; reltol = 1e-6, abstol = 1e-12,
                    saveat = 1800.0, maxiters = 10^7)
    else
        # frozen + (progress and/or het): forced stops so the periodic
        # conditions can hit (the frozen solve itself has none otherwise)
        tstops = sort!(unique!(vcat(collect(0.0:3600.0:t_end), het_tstops)))
        cbs = cb_progress === nothing ? het_cbs : (cb_progress, het_cbs...)
        sol = solve(prob, solver; reltol = 1e-6, abstol = 1e-12,
                    saveat = 1800.0, maxiters = 10^7,
                    callback = CallbackSet(cbs...), tstops = tstops)
    end
    SciMLBase.successful_retcode(sol) || error("BoxCore: solve failed: ", sol.retcode)

    names = String.(getname.(unknowns(sys)))
    u = Matrix{Float64}(undef, length(sol.t), length(names))
    for k in eachindex(sol.t)
        u[k, :] .= sol.u[k]
    end
    return BoxResult(Vector{Float64}(sol.t), names, u)
end

# —— export ————————————————————————————————————————————————————————————————————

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

end # module BoxCore
