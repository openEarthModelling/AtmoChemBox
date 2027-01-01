# Usage and comparison thresholds are in julia_runner/README.md.
ENV["MKL_NUM_THREADS"] = "1"
ENV["OMP_NUM_THREADS"] = "1"
include(joinpath(@__DIR__, "..", "drivers", "het_box.jl"))
using LinearAlgebra
BLAS.set_num_threads(1)

function prepare(name)
    path = find_mech_yaml(name)
    if BACKEND === :interfaces
        @assert !isdefined(Main, :GEOS_Chem_Het)
        run = GEOS_Chem_Interfaces.load_box(path; backend=BACKEND)
        @assert isempty(run.box.hets)
        return run
    end
    box = load_and_lower(path; rate_handlers=het_box_handlers(), photo_type=Photolysis,
        het_type=Union{GEOS_Chem_HetUptake, GEOS_Chem_KMT, GEOS_Chem_KCld,
                       GEOS_Chem_So2MP, GEOS_Chem_CloudMDL})
    return (; box)
end

# Five-point Gauss-Legendre quadrature of the dense solution on each accepted
# step. Use the previous tick's held coefficients up to the instant of refresh.
const NODES = ((0.0, 0.5688888888888889),
               (-0.5384693101056831, 0.4786286704993665), (0.5384693101056831, 0.4786286704993665),
               (-0.9061798459386640, 0.2369268850561891), (0.9061798459386640, 0.2369268850561891))

function track_flux(run, case)
    legacy = BACKEND === :legacy
    indices = legacy ? [h.j for h in run.box.hets] : [r.yaml_index for r in run.rows]
    mech = run.box.mech
    gas = run.box.gas
    names, pos = gas.names, gas.index
    state = Dict(sp.id => pos[sp.name] for sp in mech.species)
    orders = [[state[id] => Int(n) for (id, n) in mech.reactions[j].reactants] for j in indices]
    held = zeros(length(indices))
    flux = zeros(length(indices))
    stripped = isnothing(case.positive_guard)
    educts = stripped ? (DEPLETE_RESERVOIRS..., "H2O", "HBr", "HCl") : DEPLETE_RESERVOIRS
    baths = [pos[n] for n in educts]
    withdrawn = zeros(length(baths))
    after = Vector{Float64}[]
    function refresh!(t, u)
        push!(after, u[baths])
        c = Dict(nm => u[j] * State.ODE_X for (j, nm) in enumerate(names))
        sc = case.scenario(t, c)
        if legacy
            for (i,h) in enumerate(run.box.hets)
                order = sum(last, orders[i])
                held[i] = geos_chem_het_k(h.kin, sc, c) * State.ODE_X^(order - 1)
            end
        else
            rates = GEOS_Chem_Interfaces.snapshot(run.rows, sc, c)
            held .= getfield.(rates, :k_si)
        end
    end
    refresh!(0.0, [case.u0[n] for n in names])
    original = case.layer.cb
    function step!(integ)
        half = (integ.t - integ.tprev) / 2
        for (node, weight) in NODES
            u = integ(integ.tprev + (1 + node) * half)
            for (i, powers) in enumerate(orders)
                rate = held[i]
                for (j, n) in powers
                    rate *= gas(u, j)^n
                end
                flux[i] += half * weight * rate
            end
        end
        if original.condition(integ.u, integ.t, integ)
            before = [gas(integ.u, i) for i in baths]
            original.affect!(integ)
            concentrations = gas(integ.u)
            withdrawn .+= before .- view(concentrations, baths)
            refresh!(integ.t, concentrations)
        else
            SciMLBase.u_modified!(integ, false)
        end
    end
    cb = DiscreteCallback((u,t,integ) -> true, step!; save_positions=(false,false))
    return (; layer=(; case.layer..., cb), indices, flux, baths, after, stripped, educts, withdrawn)
end

function trajectory(name, out, tight)
    mkpath(out)
    build = @timed prepare(name)
    run = build.value
    jt = load_jtable(joinpath(@__DIR__, "..", "data"), "diurnal", name)
    reltol, abstol = tight ? (1e-8, 1e-14) : (1e-6, 1e-12)
    println("build_s=$(build.time) allocated=$(build.bytes) backend=$BACKEND $reltol $abstol")
    for seconds in (60, 3600, 86400, 345600)
        case = prepare_het_case(run.box, name, "diurnal", "deplete",
                                BACKEND === :legacy ? nothing : run)
        (; layer, indices, flux, baths, after, stripped, educts, withdrawn) = track_flux(run, case)
        result = @timed solve_run(run.box; u0=case.u0, days=seconds/86400, temperature=T0,
            solver_name="rodas5p", mode="diurnal", j_scale=1.0, jtable=jt, het_layer=layer,
            positive_species=case.positive_guard, reltol, abstol, saveat=60.0)
        sol = result.value
        @assert sol.t == collect(0.0:60.0:seconds) && all(isfinite, sol.u)
        # saveat precedes the discrete Euler withdrawal. Report the live reservoirs.
        @assert length(after) == length(sol.t)
        for (i, u) in enumerate(after)
            sol.u[i,baths] = u
        end
        if stripped
            open(joinpath(out, "withdrawals_$seconds.csv"), "w") do io
                println(io, "species,withdrawn_mol_m3")
                for (name, amount) in zip(educts, withdrawn)
                    println(io, name, ',', amount)
                end
            end
        else
            @assert all(iszero, withdrawn)
        end
        println("duration_s=$seconds solve_s=$(result.time) allocated=$(result.bytes) peak_rss=$(Sys.maxrss()) samples=$(length(sol.t))")
        open(joinpath(out, "states_$seconds.csv"), "w") do io
            println(io, "t_s,", join(sol.names, ','))
            for (i, t) in enumerate(sol.t)
                println(io, t, ',', join(view(sol.u, i, :), ','))
            end
        end
        @assert all(isfinite, flux)
        open(joinpath(out, "flux_$seconds.csv"), "w") do io
            println(io, "yaml_index,integral_mol_m3")
            for (j, value) in zip(indices, flux)
                println(io, j, ',', value)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    trajectory(ARGS[1], ARGS[2], "--tight" in ARGS)
end
