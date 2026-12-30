# Exercise the production lowering, host refresh and solver on both pinned 14.8.0 inputs.
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Het.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "host.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "interfaces", "GEOS_Chem_Interfaces.jl"))

using Test
using .BoxCore
import .GEOS_Chem_Het as Het
import .GEOS_Chem_Interfaces as GI
using ModelingToolkit: getname, unknowns
using SciMLBase: ODEProblem

function run_box(run, name, xinit)
    box = run.box
    temperature = Het.T0
    u0, dropped = build_u0(box, xinit, Het.C_AIR)
    @test isempty(dropped)
    jtable = load_jtable(joinpath(@__DIR__, "..", "data"), "frozen", name)
    options = (; u0, days=1/24, temperature, solver_name="rodas5p", mode="frozen",
                j_scale=1.0, jtable)
    if !isnothing(run.model)
        @test_throws ArgumentError solve_run(box; options...)
    end
    base = Het.prescribed_scenario()
    snapshots = Dict{Float64,Any}()
    times = Float64[]
    function scenario(t, c)
        push!(times, t)
        @test haskey(c, "NO2")
        return Het.with_overrides(base; RELHUM=t < 60 ? 40.0 : 70.0)
    end
    layer = GI.refresh_layer(run; scenario, temperature,
                             on_refresh=(t, parts) -> snapshots[t] = parts)
    if !isnothing(run.model)
        @test_throws ArgumentError solve_run(box; options..., het_layer=layer, temperature=temperature+1)
        @test_throws ArgumentError GI.refresh_layer(run; scenario=nothing, temperature)
    end
    sol = solve_run(box; options..., het_layer=layer)
    @test times == collect(0.0:60.0:3600.0)
    @test sol.t == [0.0, 1800.0, 3600.0]
    @test all(isfinite, sol.u)
    if !isnothing(run.model)
        @test Set(keys(snapshots)) == Set(times)
        @test snapshots[0.0].surfaces[11].gamma == 1e-8
        @test snapshots[60.0].surfaces[11].gamma == 1e-4
        no2 = findfirst(==("NO2"), sol.names)
        for (i, t) in enumerate(sol.t)
            parts = snapshots[t]
            diag = GI.source_diagnostics(run, sol.u[i,:], t, parts; temperature)
            k = sum(f.area * f.velocity for f in parts.surfaces) + parts.cloud
            @test diag.net ≈ k * sol.u[i,no2] rtol=1e-12
            @test diag.external[:H2O] ≈ -diag.net/2 rtol=1e-12
            @test [s.term_id for s in diag.steps] == [ones(Int, 7); 2; 3; 4; 5; 5; 6; 6; 7]
            @test diag.steps[11].gamma == parts.surfaces[11].gamma
        end
    end
    return sol
end

function unforced_rhs(box, xinit)
    u0, dropped = build_u0(box, xinit, Het.C_AIR)
    @test isempty(dropped)
    inputs = Dict{Any,Float64}(box.byname[name] => value for (name, value) in u0)
    inputs[box.Tparam] = Het.T0
    problem = ODEProblem(box.sys, inputs, (0.0, 1.0))
    du = similar(problem.u0)
    problem.f(du, problem.u0, problem.p, 0.0)
    return Dict(getname(u) => value for (u, value) in zip(unknowns(box.sys), du))
end

@testset "R784 in the complete box" for suffix in ("", "_unstripped")
    name = "geoschem_fullchem_het_1480" * suffix
    path = find_mech_yaml(name)
    @test_throws ArgumentError GI.load_box(path; backend=:unknown)
    @info "Loading 14.8.0" name
    new = GI.load_box(path; backend=:interfaces)
    old = GI.load_box(path)
    @test old.model === nothing
    @test new.model.replaced == Dict(804=>:R784)
    @test length(new.box.mech.reactions) == length(old.box.mech.reactions) == 1089
    @test length(old.box.hets) == 123
    @test [h.j for h in new.box.hets] == [h.j for h in old.box.hets if h.j != 804]
    @test [ph.j for ph in new.box.photos] == [ph.j for ph in old.box.photos]
    @test getname.(new.box.syms) == getname.(old.box.syms)
    @test new.box.sysnames == old.box.sysnames
    @test length(new.names) == 29
    @test all(n -> haskey(new.box.pindex, String(n)), new.names)
    xinit = Dict("N2"=>0.779, "H2O"=>0.012, "O2"=>0.209, "CH4"=>1.8e-6, "CO"=>1.5e-7,
                 "O3"=>4e-8, "NO"=>5e-10, "NO2"=>2e-9, "H2O2"=>1e-9, "HNO3"=>5e-10,
                 "ISOP"=>2e-9, "CH2O"=>1e-9, "MOH"=>1e-9, "HCOOH"=>2e-10, "SO2"=>4e-10)
    if isempty(suffix)
        off = GI.load_box(path; backend=:interfaces, disabled=true)
        @test_throws ArgumentError GI.refresh_layer(off; scenario=Het.prescribed_scenario(),
                                                     temperature=Het.T0)
        @test unforced_rhs(off.box, xinit) == unforced_rhs(old.box, xinit)
    end
    @info "Running 1 h with 60 s refresh" name
    result = run_box(new, name, xinit)
    reference = run_box(old, name, xinit)
    for (j, sp) in enumerate(reference.names)
        i = findfirst(==(sp), result.names)
        scale = maximum(abs, reference.u[:, j])
        @test maximum(abs, result.u[:, i] - reference.u[:, j]) <= max(1e-5 * scale, 1e-11)
    end
end
