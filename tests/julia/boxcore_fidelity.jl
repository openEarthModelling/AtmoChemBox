# boxcore_fidelity.jl — BoxCore fidelity harness (Task 5).
#
#   julia --project=<ChemMechSim> --startup-file=no \
#       tests/julia/boxcore_fidelity.jl <mech> <out_csv> <days>
#
# Solves one mechanism through BoxCore (GeosRates superset handler table for
# ALL mechanisms, per the plan's global constraints) and writes the state CSV
# in the wrf_box.jl format.  tests/test_boxcore_julia.py runs this for cbm4
# diurnal days=0.5 and compares the first 73 rows (t=0..43200 s) against the
# frozen driver CSV at julia_runner/output/data/cbm4/box_states_diurnal.csv.
#
# xinit comes from the DRIVER's built-in X_INIT literals (by including
# wrf_box.jl — its driver block is guarded by @__FILE__, so the include only
# defines the constants and BoxCore).  The frozen reference was produced from
# these literals; julia_runner/data/xinit_defaults.json carries .12e extractions that sit
# <= 1 ulp off them, and that 1 ulp amplifies to ~1e-7 (bulk) / ~1e-4 (trace
# radicals) over 12 h of stiff diurnal chemistry — far past the 1e-9 fidelity
# bar.  Fidelity isolates the BoxCore refactor, so it feeds the reference
# run's exact u0.  (The worker/JSON path is exercised by Tasks 1/6 tests.)
#
# Any failure (load, lower, solve retcode) throws — Julia exits non-zero with
# the message, which the pytest side turns into the assertion text.

using Printf

const JULIA_DIR = normpath(joinpath(@__DIR__, "..", "..", "julia_runner"))
const MECH_DIR = normpath(joinpath(JULIA_DIR, "..", "mechanisms"))

# Family layout: mechanisms/<family>/<mech>.yaml (stems unique repo-wide)
function mech_yaml(name::AbstractString)
    for d in readdir(MECH_DIR)
        p = joinpath(MECH_DIR, d, name * ".yaml")
        isfile(p) && return p
    end
    error("boxcore_fidelity: no mechanism $name.yaml under any mechanisms/<family>/")
end

# GeosRates is the superset host (WRF surface + gc-* classes, one handler
# table) — used for ALL mechanisms here and by the Task 6 worker, matching the
# wrf_box.jl geoschem path.  Never also include WrfRates.jl separately.
include(joinpath(JULIA_DIR, "src", "GeosRates.jl"))
using .GeosRates

# wrf_box.jl brings BoxCore (its own include) plus the scenario constants and
# the X_INIT literals; the CLI driver block below them is @__FILE__-guarded
# and does not run.
include(joinpath(JULIA_DIR, "drivers", "wrf_box.jl"))
using .BoxCore

function main()
    length(ARGS) == 3 ||
        error("usage: julia --project=<ChemMechSim> tests/julia/boxcore_fidelity.jl <mech> <out_csv> <days>")
    mech_name = ARGS[1]
    out_csv = ARGS[2]
    days = parse(Float64, ARGS[3])
    mode = "diurnal"           # fidelity reference is the diurnal CSV

    src = mech_yaml(mech_name)

    println("loading ", basename(src), " ...")
    t_low = @elapsed lb = BoxCore.load_and_lower(src;
                                                 rate_handlers = geos_rate_handlers(),
                                                 photo_type = WrfPhotolysis)
    @printf("  %d species, %d reactions, %d eliminated, lowered in %.1f s (peak %.2f GiB)\n",
            length(lb.mech.species), length(lb.mech.reactions), lb.skipped,
            t_low, Sys.maxrss() / 2^30)

    # the frozen reference's initial conditions — the driver's own literals
    xinit = haskey(X_INIT, mech_name) && !isempty(X_INIT[mech_name]) ?
            X_INIT[mech_name] :
            merge(X_INIT_COMMON, Dict{String,Float64}("ISOP" => 2.0 * PPB))
    u0, dropped = BoxCore.build_u0(lb, xinit, C_AIR)
    for k in dropped
        @warn "xinit key '$k' matches no species in $mech_name — dropped"
    end

    jt = BoxCore.load_jtable(joinpath(JULIA_DIR, "data"), mode, mech_name)
    @printf("  %s table: %d steps x %d channels\n", mode, length(jt.ptimes),
            length(jt.pchans))
    println("solving ", days, " days with rodas5p (", mode, " photolysis) ...")
    t_sol = @elapsed r = BoxCore.solve_run(lb; u0 = u0, days = days,
                                           temperature = T0,
                                           solver_name = "rodas5p", mode = mode,
                                           j_scale = 1.0, jtable = jt,
                                           progress = nothing)
    @printf("  solved in %.1f s\n", t_sol)

    open(out_csv, "w") do io
        BoxCore.write_csv(io, r)
    end
    println("wrote ", out_csv, " (", length(r.t), " rows)")
    return nothing
end

main()
