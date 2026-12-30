# LinearSolve can load MKL independently of Julia's BLAS provider.
ENV["MKL_NUM_THREADS"] = "1"
ENV["OMP_NUM_THREADS"] = "1"
include(joinpath(@__DIR__, "..", "drivers", "het_box.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "interfaces", "GEOS_Chem_Interfaces.jl"))
import .GEOS_Chem_Interfaces as GI
using LinearAlgebra: BLAS
using Statistics: median

function timed_hour(run, name, table)
    case = prepare_het_case(run.box, name, "diurnal", "het", isnothing(run.model) ? nothing : run)
    GC.gc()
    return @timed solve_run(run.box; u0=case.u0, days=1/24, temperature=T0,
        solver_name="rodas5p", mode="diurnal", j_scale=1.0, jtable=table,
        het_layer=case.layer, positive_species=case.positive_guard)
end

function benchmark(name)
    trials = 5
    path = find_mech_yaml(name)
    table = load_jtable(joinpath(@__DIR__, "..", "data"), "diurnal", name)
    warm = Dict{Symbol,NamedTuple}()
    samples = NamedTuple[]
    for trial in 0:trials
        reference = nothing
        for backend in (:legacy, :interfaces)
            GC.gc()
            build = @timed GI.load_box(path; backend)
            run = build.value
            @assert length(run.box.mech.reactions) == 1089
            @assert (backend === :legacy ? length(run.box.hets) : length(run.model.replaced)) == 123
            # Reuse a compiled system for hot solves. Each solve gets fresh callbacks and state.
            trial == 0 && (warm[backend] = run)
            measured = timed_hour(warm[backend], name, table)
            result = measured.value
            @assert result.t == collect(0.0:600.0:3600.0) && all(isfinite, result.u)
            @assert result.u[end, findfirst(==("PSO4AQ"), result.names)] > 0
            o3 = result.u[:, findfirst(==("O3"), result.names)]
            @assert first(o3) != last(o3)
            if backend === :legacy
                reference = result
            else
                @assert Set(reference.names) == Set(result.names)
                for (i, sp) in enumerate(reference.names)
                    expected = reference.u[:, i]
                    actual = result.u[:, findfirst(==(sp), result.names)]
                    @assert maximum(abs, actual - expected) <= max(1e-5 * maximum(abs, expected), 1e-11) sp
                end
            end
            stats = (; build_s=build.time, solve_s=measured.time,
                     build_bytes=build.bytes, solve_bytes=measured.bytes)
            println((; name, backend, trial, stats..., solve_compile_s=measured.compile_time, o3=last(o3)))
            flush(stdout)
            trial > 0 && push!(samples, (; backend, stats...))
        end
    end
    for backend in (:legacy, :interfaces)
        rows = filter(r -> r.backend === backend, samples)
        println("$name $backend successful=$(length(rows)) failures=$(trials - length(rows))")
        for field in (:build_s, :solve_s, :build_bytes, :solve_bytes)
            values = getproperty.(rows, field)
            println("  $field median=$(median(values)) range=$(extrema(values))")
        end
    end
end

BLAS.set_num_threads(1)
@show VERSION pathof(ChemMechSim) pkgversion(ChemMechSim) Threads.nthreads() BLAS.get_num_threads()
@show Sys.CPU_NAME Sys.CPU_THREADS Sys.loadavg()
flush(stdout)
benchmark("geoschem_fullchem_het_1480")
benchmark("geoschem_fullchem_het_1480_unstripped")
@show Sys.maxrss() Sys.loadavg()
