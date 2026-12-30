
# ═════════════════════════════════════════════════════════════════════════════
# The refresh layer (the law module owns its update protocol)
# ═════════════════════════════════════════════════════════════════════════════

"""Species whose state concentrations feed the refresh walk's c dict
(molec/cm³): the γ kernels read O3 (gam_o3_br, and GEOS_Chem_KMT's div-o3 gate);
the N2O5 reactor reads NIT/SALACL + NITs/SALCCL; every second-order row
reads its mw_species for the kIIR1Ltd guards (GEOS_Chem_KMT's γ cap too); the P2
`state-second-order` rows additionally read their gas educt (H2O/HCl/HBr/
SO2 — kept as state reactants, so kII's educt-side lifetime floor follows
the tracer; P4's SO2uptkby* rows the same, educt-limiting fold).  The
PRESCRIBED educts (option B) are scenario values, NOT state reads.
P4: GEOS_Chem_CloudMDL reads CH2O + MDL (the SafeDiv yield ratio — no
mw_species-style uptake); GEOS_Chem_So2MP reads NOTHING (pure scenario-param
passthrough).  Gap 3 (statechain seam, 2026-11-03): the base list also
carries SO4/SO4s/HMS/HCl/HNO3/HCOOH/ACTA — the SET_SO2 state-derivation
chain's reads (box-constant tracers with no KPP reactions of their own);
NOT SALACL/SALCCL again — the chain reads those reservoirs through
HetScenario.educt_conc (they stay in the base list for the N2O5 reactor
only).  The option-B STRIPPED educt reservoirs (SALAAL/SALCAL/SALACL/
SALCCL/BrSALA/BrSALC) join per-row below: inert extra entries in the pin
modes (their fuel flows through HetScenario.educt_conc, not c), but the
deplete experiment (2026-11-03) seeds them into the state and reads them
LIVE — the scenario override feeds educt_conc from c and the N2O5
reactor's SALACL/SALCCL read the same evolving values.  Derived from the
loaded laws — no name guessing; absent-from-state names are simply
missing from c (the kernels' own get(c,·,0.0) reads 0: an eliminated or
never-initialized tracer)."""
function geos_chem_het_c_species(hets)
    names = String["O3", "NIT", "SALACL", "NITs", "SALCCL",
                   "SO4", "SO4s", "HMS", "HCl", "HNO3", "HCOOH", "ACTA"]
    for h in hets
        if h.kin isa GEOS_Chem_KCld
            # no mw_species — its state reads are SO2 only (the entry gate's
            # v/v floor and row 6's ÷[SO2] compensation)
            push!(names, "SO2")
        elseif h.kin isa GEOS_Chem_CloudMDL
            append!(names, ("MDL", "CH2O"))
        elseif h.kin isa GEOS_Chem_So2MP
            # pure passthrough — no state reads
        else
            push!(names, h.kin.mw_species)
        end
        if h.kin isa GEOS_Chem_HetUptake && h.kin.state_second_order !== nothing
            push!(names, h.kin.state_second_order)
        end
        # the option-B STRIPPED educt reservoirs (deplete-experiment state
        # reads — see the docstring; extra inert entries in the pin modes)
        h.kin isa GEOS_Chem_HetUptake && h.kin.second_order !== nothing &&
            push!(names, h.kin.second_order)
        h.kin isa GEOS_Chem_KMT && push!(names, h.kin.educt)
    end
    return unique(names)
end

"""    scenario_applier(scenario) -> (t, c) -> HetScenario

Normalize `geos_chem_het_layer`'s scenario into a 2-arg applier: a constant
`HetScenario` ignores both args; a 1-arg Function `t -> HetScenario`
(the time-interpolated form) is wrapped ignoring `c`; a 2-arg Function
`(t, c) -> HetScenario` (the statechain seam — `c` the refresh walk's
species concentrations [molec/cm³]) passes through verbatim.  Arity
dispatch is `hasmethod(scenario, Tuple{Float64, Dict{String,Float64}})`:
an anonymous `(t, c) -> ...` closure has untyped parameters, so the
concrete 2-tuple query is true for it and false for `t -> sc`."""
function scenario_applier(scenario)
    scenario isa Function || return (_, _) -> scenario
    hasmethod(scenario, Tuple{Float64, Dict{String,Float64}}) && return scenario
    return (t, _) -> scenario(t)
end

"""    geos_chem_het_layer(lb; scenario, dt = 60.0) -> (init, cb, tstops)

The gc-het refresh layer, owned by the LAW module (any driver can host it;
the mechanism + a scenario is all it needs).  From a lowered box carrying
GEOS_Chem_HetUptake / GEOS_Chem_KMT / GEOS_Chem_KCld / GEOS_Chem_So2MP / GEOS_Chem_CloudMDL rows
(BoxCore.load_and_lower(...;
het_type = Union{GEOS_Chem_HetUptake,GEOS_Chem_KMT,GEOS_Chem_KCld,GEOS_Chem_So2MP,GEOS_Chem_CloudMDL}))
and a scenario — a
`HetScenario` (constant), a
Function `t -> HetScenario` (time-interpolated, evaluated at t=0 and once
per tick), or a 2-arg Function `(t, c) -> HetScenario` (the statechain
seam — `c` the per-tick species concentrations [molec/cm³]; all three
forms normalized by `scenario_applier`) — builds the whole zero-order-hold
protocol over the parameters
symbolic_rate minted (shared walk with `_row_plan`; scenario inputs, branchy
γ values, gate factors, cloud scalars, reactor parts, k_K1 folds, and the
K_CLD chain's ~29 shared intermediates):

  `init(u0)`    -> Vector{Pair{Any,Float64}}: every parameter at t=0 computed
                  from u0 (the DiscreteCallback first fires at the END of the
                  first dt step — the explicit t=0 pass avoids a one-step
                  decay lag; het uptake runs day and night, so unlike
                  photolysis there is no benign all-zero first interval)
  `cb`          -> DiscreteCallback refreshing every parameter on the dt grid;
                  c maps the geos_chem_het_c_species names to state concentrations
                  [molec/cm³] (u [mol/m³] × X = 6.02214076e17; missing/
                  eliminated species read as 0)
  `tstops(t_end)` -> Vector{Float64}: the dt grid through t_end

The scenario's T must equal the box temperature (the resistor reads the box
T parameter, set once by solve_run).  BoxCore.solve_run takes the triple as
`het_layer` and stays mechanism-generic (it never imports this module)."""
function geos_chem_het_layer(lb; scenario, dt::Float64 = 60.0, extra=nothing)
    isempty(lb.hets) && isnothing(extra) &&
        error("geos_chem_het_layer: no gc-het rows in the lowered box — load ",
              "with het_type = Union{GEOS_Chem_HetUptake,GEOS_Chem_KMT,GEOS_Chem_KCld,",
              "GEOS_Chem_So2MP,GEOS_Chem_CloudMDL}")
    scen_at = scenario_applier(scenario)
    sys = lb.sys
    cspecies = geos_chem_het_c_species(lb.hets)
    if !isnothing(extra)
        union!(cspecies, extra.species)
        symbols = [lb.pindex[String(name)] for name in extra.names]
        set_extra! = setp(sys, symbols)
    end
    uidx = Dict(String(getname(u)) => i for (i, u) in enumerate(unknowns(sys)))
    # one (setter, value-fn) per DISTINCT minted name — shared params deduped
    # (same name, same value); a name the walk emits but the system lacks
    # means symbolic_rate and _row_plan diverged → loud error
    plans = Dict{Symbol,Any}()
    for h in lb.hets
        for (name, fn) in _row_plan(h.kin, h.j)
            haskey(plans, name) || (plans[name] = fn)
        end
    end
    setters = @NamedTuple{sym::Any, set::Any, fn::Any}[]
    for name in sort!(collect(keys(plans)))   # deterministic refresh order
        sym = get(lb.pindex, String(name), nothing)
        sym === nothing && error(
            "geos_chem_het_layer: plan parameter ", name, " not in the lowered ",
            "system — the symbolic_rate/_row_plan walk diverged; reload the ",
            "mechanism")
        # sym feeds init's ODEProblem op pairs; set (the setp callable) feeds
        # the in-solve refresh — never the same object (a setp wrapper is not
        # a valid op key)
        push!(setters, (sym = sym, set = setp(sys, sym), fn = plans[name]))
    end
    X = ODE_X                       # mol/m³ -> molec/cm³
    init = function (u0)
        c0 = Dict{String,Float64}(nm => u0[nm] * X
                                  for nm in cspecies if haskey(u0, nm))
        sc0 = scen_at(0.0, c0)
        pairs = [row.sym => row.fn(sc0, c0) for row in setters]
        if !isnothing(extra)
            append!(pairs, symbols .=> extra.values(0.0, sc0))
        end
        return pairs
    end
    apply! = function (integ)
        c = Dict{String,Float64}(nm => integ.u[uidx[nm]] * X
                                 for nm in cspecies if haskey(uidx, nm))
        sc = scen_at(integ.t, c)  # once per tick — scenario evaluated at (t, c)
        for row in setters
            row.set(integ, row.fn(sc, c))
        end
        isnothing(extra) || set_extra!(integ, extra.values(integ.t, sc))
        return nothing
    end
    # Compare against the exact stop times. For example, mod(0.3, 0.1) is nonzero.
    grid = Ref(0.0:dt:0.0)
    function tstops(t_end)
        grid[] = 0.0:dt:t_end
        return collect(grid[])
    end
    cb = DiscreteCallback((u, t, integ) -> insorted(t, grid[]),
                          apply!; save_positions = (false, false))
    return (init = init, cb = cb, tstops = tstops)
end

# ═════════════════════════════════════════════════════════════════════════════
# KPP reference-box timeline export — moved verbatim from
# state/scenarios.jl (restructure stage ②a, 2026-11-05): the dump
# machinery is runtime export glue (kpp_dump_row! calls geos_chem_het_k,
# defined law-side), while the header CONSTANTS KPP_TIMELINE_HEADER /
# KPP_STATEHET_COLS stay in the scenarios shard (the
# tests/test_kpp_phase1_export.py path contract).
# ═════════════════════════════════════════════════════════════════════════════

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
        print(io, ',', geos_chem_het_k(kin, sc, c))
    end
    println(io, ',', geos_chem_het_k(mdl_kin, sc, c))
    return nothing
end
