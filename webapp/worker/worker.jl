# webapp/worker/worker.jl — the persistent MechBox Julia worker (Task 6).
#
#   julia --project=<ChemMechSim> --startup-file=no webapp/worker/worker.jl
#
# Speaks the Task-3 JSONL stdio protocol; webapp/worker/protocol.py is the
# Python client and the wire contract.  One command per stdin line, one event
# per stdout line, EVERY line flushed.  All solving logic lives in
# julia_runner/src/BoxCore.jl (load+lower, build_u0, jtable, solve, CSV) — this file
# owns only the protocol, the LRU of lowered systems, and logging discipline:
# stdout carries events EXCLUSIVELY (a stray println corrupts the pipe);
# diagnostics go to stderr, which the Python side appends to worker.log.
#
# Ops:
#   {"op": "ping"}                     -> ready{pid}   (also sent at startup)
#   {"op": "lower", "mech": <name>}    -> lowered{mech, seconds, rss_gib, cached}
#   {"op": "run", "run_id": ..., "mech": ..., "days": ..., "temperature_k": ...,
#    "solver": ..., "mode": ..., "j_scale": ..., "csv_out": ..., "xinit": {...}}
#                                     -> lowered -> progress{run_id, t_s, t_end_s}*
#                                        -> done{run_id, rows, seconds}
#   unknown op / any throw             -> error{run_id, message}; the loop CONTINUES
#
# Inbound lines are jsonflat (webapp/jsonflat.py): every float carries a
# decimal dot, so YAML.load (YAML 1.1) reads it as a number, and species keys
# such as "NO" arrive quoted (never a YAML boolean).  Outbound lines go
# through jline() below, which mirrors jsonflat's rules exactly — floats as
# <d>.<dddddddddddd>e±dd with the dot (%.12e), the same string escapes — so
# json.loads on the Python side round-trips bit-identically.
#
# Documented divergences from the wrf_box.jl driver path: xinit arrives as a
# per-run dict (mole fractions) instead of driver literals, and c_air is
# derived from the command's temperature (P0/(R_GAS·T), P0 = 101325 Pa —
# Scenario.pressure_pa is not on the wire).  Resulting runs differ from
# driver-literal runs by ~1e-4 in trace species over 12 h (1-ulp double
# differences amplified by stiff radical chemistry) — expected and accepted.

using ChemMechSim      # preloaded once, before `ready`: BoxCore/Photolysis/WRF_Chem/GEOS_Chem_Gas
using ModelingToolkit  # load them too, so the first command after ready does
using OrdinaryDiffEq   # not pay package-load latency
using YAML
using Printf

const JULIA_DIR = normpath(joinpath(@__DIR__, "..", "..", "julia_runner"))

# Mechanism resolution goes through BoxCore.find_mech_yaml (the ONE resolver
# since 2026-11-05; this file's own mech_yaml loop was a stale copy of it).

# Photolysis superset (2026-11-06): the shared photolysis core is preloaded
# ONCE, then BOTH family roots are included next to it — one type identity per
# session.  The handler superset is the DICT-LEVEL merge of the two families'
# tables (type-coherent because the shared module is a single copy); both
# families re-export the same Photolysis binding, so the bare name below
# resolves unambiguously.
include(joinpath(JULIA_DIR, "src", "Photolysis.jl"))
include(joinpath(JULIA_DIR, "src", "WRF_Chem", "WRF_Chem.jl"))
using .WRF_Chem
include(joinpath(JULIA_DIR, "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
using .GEOS_Chem_Gas

include(joinpath(JULIA_DIR, "src", "BoxCore.jl"))
using .BoxCore

# wrf_box.jl scenario constants (R_GAS not from a units library on purpose:
# the driver's c_air semantics are the contract here).
const P0 = 101325.0        # Pa
const R_GAS = 8.314        # J/(mol·K)

# LRU cap for lowered systems (RunManager injects MECHBOX_LRU into the env).
const LRU_CAP = let s = get(ENV, "MECHBOX_LRU", "")
    n = tryparse(Int, s)
    n === nothing ? 8 : max(1, n)   # unset/unparsable -> 8; 0 or negative -> 1
end

# —— LRU of lowered systems ————————————————————————————————————————————————————
# Dict + age vector: BOX_ORDER lists cached mechs oldest-touched first; a hit
# refreshes recency, an insert pushes newest, and entries beyond LRU_CAP are
# evicted from the front (oldest).  Safe to reuse a cached LoweredBox across
# runs: build_u0 is re-entrant on one (it empties lb.carried itself) and the
# loop is strictly one op at a time, so nothing aliases an evicted box.

const BOXES = Dict{String,LoweredBox}()
const BOX_ORDER = String[]

"""Lower `mech` (or fetch it from the LRU cache): `(lb, cached, seconds)`.

`seconds` is the measured load_and_lower time — exactly 0.0 on a cache hit
(the `cached` flag lets the consumer tell the two apart)."""
function lower_cached(mech::String)
    hit = findfirst(==(mech), BOX_ORDER)
    if hit !== nothing
        deleteat!(BOX_ORDER, hit)
        push!(BOX_ORDER, mech)                 # refresh recency
        return BOXES[mech], true, 0.0
    end
    src = find_mech_yaml(mech)
    t_low = @elapsed lb = load_and_lower(src;
                                         rate_handlers = merge(wrf_chem_handlers(),
                                                               geos_chem_gas_handlers()),
                                         photo_type = Photolysis)
    BOXES[mech] = lb
    push!(BOX_ORDER, mech)
    while length(BOX_ORDER) > LRU_CAP
        delete!(BOXES, popfirst!(BOX_ORDER))   # evict the least-recently used
    end
    return lb, false, t_low
end

# —— outbound JSONL ————————————————————————————————————————————————————————————
# jline mirrors webapp/jsonflat.py: floats via %.12e (always a dot), bools as
# true/false, ints plain, strings with jsonflat's escape set (other control
# characters dropped).  Outbound floats are read by json.loads — no YAML 1.1
# float quirk on this direction — but keeping the identical format means both
# directions of the link use one serialization rule.

const _ESCAPES = Dict('"' => "\\\"", '\\' => "\\\\", '\n' => "\\n",
                      '\r' => "\\r", '\t' => "\\t")

function jstring(s::AbstractString)
    out = IOBuffer()
    write(out, '"')
    for ch in s
        esc = get(_ESCAPES, ch, nothing)
        if esc !== nothing
            write(out, esc)
        elseif ch >= ' '
            write(out, ch)
        end  # other control characters: dropped, jsonflat behavior
    end
    write(out, '"')
    return String(take!(out))
end

jvalue(v::Bool) = v ? "true" : "false"
jvalue(v::Integer) = string(v)
jvalue(v::AbstractFloat) = @sprintf("%.12e", v)
jvalue(v::AbstractString) = jstring(v)

"""Serialize one flat event dict to a single JSON line and write+flush it.

The ONLY function allowed to write stdout.  Flush after every line: the
Python reader thread blocks on the pipe until the newline lands in its buffer.
"""
function jline(d::Dict)
    parts = String[]
    for (k, v) in d
        push!(parts, jstring(String(k)) * ": " * jvalue(v))
    end
    println(stdout, "{" * join(parts, ", ") * "}")
    flush(stdout)
    return nothing
end

"""Worker's resident set in GiB — Sys.maxrss()/2^30, the wrf_box.jl
convention (ru_maxrss is KiB on Linux).  maxrss is the PEAK RSS: it never
decreases after an evicted box is collected, which is what pool sizing
(Task 9) wants to know anyway."""
rss_gib() = Sys.maxrss() / 2^30

emit_lowered(mech, cached, seconds) =
    jline(Dict("type" => "lowered", "mech" => mech, "seconds" => seconds,
               "rss_gib" => rss_gib(), "cached" => cached))

# —— op handlers ———————————————————————————————————————————————————————————————

cmd_run_id(cmd::Dict) = String(get(cmd, "run_id", ""))

function handle_lower(cmd::Dict)
    mech = String(get(cmd, "mech", ""))
    isempty(mech) && error("worker: lower op needs a 'mech' key")
    _, cached, t_low = lower_cached(mech)
    emit_lowered(mech, cached, t_low)
    return nothing
end

function handle_run(cmd::Dict)
    run_id = cmd_run_id(cmd)
    t0 = time()
    mech = String(get(cmd, "mech", ""))
    isempty(mech) && error("worker: run op needs a 'mech' key")
    csv_out = String(get(cmd, "csv_out", ""))
    isempty(csv_out) && error("worker: run op needs a 'csv_out' key")

    days = Float64(get(cmd, "days", 4.0))
    temperature = Float64(get(cmd, "temperature_k", 298.0))
    solver = String(get(cmd, "solver", "rodas5p"))
    mode = String(get(cmd, "mode", "diurnal"))
    j_scale = Float64(get(cmd, "j_scale", 1.0))

    lb, cached, t_low = lower_cached(mech)
    emit_lowered(mech, cached, t_low)

    # xinit: mole fractions -> mol/m³ through c_air (BoxCore does the multiply)
    raw = get(cmd, "xinit", nothing)
    raw isa AbstractDict || error("worker: run op needs an 'xinit' mapping")
    xinit = Dict{String,Float64}(String(k) => Float64(v) for (k, v) in raw)
    c_air = P0 / (R_GAS * temperature)
    u0, dropped = build_u0(lb, xinit, c_air)
    isempty(dropped) ||
        @warn "xinit keys matching no species dropped" mech = mech keys = dropped

    jt = load_jtable(joinpath(JULIA_DIR, "data"), mode, mech)
    t_end = days * 86400.0
    progress_cb = t -> jline(Dict("type" => "progress", "run_id" => run_id,
                                  "t_s" => t, "t_end_s" => t_end))
    r = solve_run(lb; u0 = u0, days = days, temperature = temperature,
                  solver_name = solver, mode = mode, j_scale = j_scale,
                  jtable = jt, progress = progress_cb)

    outdir = dirname(abspath(csv_out))
    isdir(outdir) || mkpath(outdir)
    open(csv_out, "w") do io
        write_csv(io, r)
    end

    # seconds = the whole op (lower + u0 + solve + CSV write) — what the user
    # waited; on a cached lower the lowering part is ~0 of it.
    jline(Dict("type" => "done", "run_id" => run_id, "rows" => length(r.t),
               "seconds" => time() - t0))
    return nothing
end

# —— read-line loop ————————————————————————————————————————————————————————————

function main()
    jline(Dict("type" => "ready", "pid" => getpid()))
    for line in eachline(stdin)
        stripped = strip(line)
        isempty(stripped) && continue
        run_id = ""
        try
            cmd = YAML.load(IOBuffer(String(stripped)))
            cmd isa Dict || error("worker: command is not a mapping")
            op = get(cmd, "op", nothing)
            if op == "ping"
                jline(Dict("type" => "ready", "pid" => getpid()))
            elseif op == "lower"
                handle_lower(cmd)
            elseif op == "run"
                run_id = cmd_run_id(cmd)
                handle_run(cmd)
            else
                jline(Dict("type" => "error", "run_id" => cmd_run_id(cmd),
                           "message" => "unknown op: $(repr(op))"))
            end
        catch err
            @error "op failed" exception = (err, catch_backtrace())
            msg = err isa ErrorException ? err.msg : sprint(showerror, err)
            jline(Dict("type" => "error", "run_id" => run_id, "message" => msg))
        end
    end
    return 0  # EOF on stdin (WorkerProc.kill closes the pipe): exit cleanly
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main())
end
