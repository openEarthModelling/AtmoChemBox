# Run with julia --project=/path/to/ChemMechSim.jl julia_runner/test/test_geos_interfaces.jl
include(joinpath(@__DIR__, "..", "src", "BoxCore.jl"))
include(joinpath(@__DIR__, "..", "src", "Photolysis.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Gas.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "GEOS_Chem_Het.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "host.jl"))
include(joinpath(@__DIR__, "..", "src", "GEOS_Chem", "interfaces", "GEOS_Chem_Interfaces.jl"))

module GEOSInterfaceTests

using Test
using ChemMechSim
using ChemMechSim.Interfaces
using OrdinaryDiffEq: solve, Tsit5, ReturnCode
using SciMLBase: ODEProblem, DiscreteCallback
using ModelingToolkit: Initial
import ..BoxCore: find_mech_yaml
import ..BoxCore
import ..PhotolysisCore: Photolysis
import ..GEOS_Chem_Het as Het
import ..GEOS_Chem_Interfaces as GI
import ..het_box_handlers

const STANDARD = find_mech_yaml("geoschem_fullchem_het_1480")
const UNSTRIPPED = find_mech_yaml("geoschem_fullchem_het_1480_unstripped")
const BINS = (:DU1, :DU2, :DU3, :DU4, :DU5, :DU6, :DU7, :SUL, :BKC, :ORC, :SSA, :SSC, :SLA, :IIC)
const TERMS = (1, 1, 1, 1, 1, 1, 1, 2, 3, 4, 5, 5, 6, 6)
const CLEAR = Het.HetScenario(T=298.0, NUMDEN=2.46e19, RELHUM=55.0,
    xArea=zeros(14), xRadi=fill(1e-5, 14), CldFr=0.0, ClearFr=1.0, aLiq=0.0, aIce=0.0)

areas(; bins...) = [get(bins, id, 0.0) for id in BINS]
frequency(parts) = sum(p.area * p.velocity for p in parts.surfaces) + parts.cloud

function load_recipe(path)
    rows = GI.inventory(path).rows
    return only(r for r in rows if r.mechanism == "fullchem-14.8.0" && GI.source_id(r) === :R784_c1)
end

function contributions(row, sc)
    parts = only(GI.snapshot([row], sc, Dict{String,Float64}())).parts
    return (; surfaces=Tuple(parts[1:end-1]), cloud=last(parts).frequency)
end

# Independent CGS reference from 14.8.0 rateLawUtilFuncs.F90, Ars_L1k (line 77).
function aerosol_k(sc, area, radius, gamma)
    radius < 1e-30 && return 0.0
    D = 9.45e17 / sc.NUMDEN * sqrt(sc.T * (3.472e-2 + 1 / 46.01))
    return area / (radius / D + 2.749064e-4 * sqrt(46.01 / sc.T) / gamma)
end

# R784 has only a liquid branch. Solve CloudHet's quadratic for the in-cloud
# mass fraction x/(1+x) directly (rateLawUtilFuncs.F90, lines 250-278).
function cloud_k(sc)
    f = sc.CldFr
    f < 1e-4 && return 0.0
    k = aerosol_k(sc, sc.aLiq / f, sc.rLiq, 1e-8)
    b = 3600 * k * (1 - f)
    return k * 2f / (1 + b + sqrt((1 + b)^2 - 4b * f))
end

@testset "fullchem 14.8.0 R784.c1" begin
    recipe = load_recipe(STANDARD)
    retained = load_recipe(UNSTRIPPED)
    @testset "frozen source and channel" begin
        for (r, variant) in ((recipe, :standard), (retained, :unstripped))
            @test (r.mechanism, r.variant, r.source, r.channel) ==
                  ("fullchem-14.8.0", variant, :R784, :c1)
            @test r.yaml_index == 804
            @test r.rate_function == "NO2uptk1stOrdAndCloud"
            @test r.equation == "NO2 => 0.5 HNO3 + 0.5 HNO2"
            @test r.law.mw == 46.01
            s = contributions(r, CLEAR)
            @test map(p -> p.id, s.surfaces) == BINS
            @test map(p -> p.term_id, s.surfaces) == TERMS
            @test length(r.law.terms) == 7
        end
        # The same source number and YAML index in 14.5.0 describe NO3 uptake.
        @test_throws ArgumentError load_recipe(find_mech_yaml("geoschem_fullchem_het"))
        mktempdir() do dir
            drifted = joinpath(dir, basename(STANDARD))
            write(drifted, replace(read(STANDARD, String), "# R784:" => "# R9999:"))
            @test_throws ArgumentError load_recipe(drifted)
        end
    end

    full = load_mechanism(STANDARD; rate_type_handlers=het_box_handlers())
    row = full.reactions[recipe.yaml_index]
    legacy(sc) = Het.geos_chem_het_k(row.kinetics, sc, Dict{String,Float64}())
    salt = Het.with_overrides(CLEAR; xArea=areas(SSA=1e-5))
    @testset "SSA relative humidity (%) and loss frequency (s⁻¹)" begin
        for (rh, gamma, k) in ((25.0, 1e-8,      9.257573360208e-10),
                               (40.0, 1e-8,      9.257573360208e-10),
                               (55.0, 5.0005e-5, 4.629113581032e-6),
                               (70.0, 1e-4,      9.257029519608e-6),
                               (95.0, 1e-4,      9.257029519608e-6))
            sc = Het.with_overrides(salt; RELHUM=rh)
            parts = contributions(recipe, sc)
            ssa = only(p for p in parts.surfaces if p.id == :SSA)
            @test ssa.gamma ≈ gamma rtol=1e-12
            @test ssa.area ≈ 1e-3 rtol=1e-12
            @test ssa.area * ssa.velocity ≈ k rtol=1e-12
            @test frequency(parts) ≈ k rtol=1e-12
            @test frequency(parts) ≈ legacy(sc) rtol=1e-10
            @test iszero(parts.cloud)
        end
    end

    liquid = Het.with_overrides(CLEAR; CldFr=0.25, ClearFr=0.75, aLiq=2e-3, rLiq=1e-3)
    @testset "liquid-only entrainment and exact shutoff" begin
        for f in (prevfloat(1e-4), 1e-4, 0.25, 1.0)
            sc = Het.with_overrides(liquid; CldFr=f, ClearFr=1-f)
            parts = contributions(recipe, sc)
            @test parts.cloud ≈ cloud_k(sc) rtol=1e-10
            @test frequency(parts) ≈ legacy(sc) rtol=1e-10
        end
        for sc in (CLEAR, Het.with_overrides(liquid; aLiq=0.0, aIce=1e-3),
                   Het.with_overrides(liquid; CldFr=0.0, ClearFr=1.0),
                   Het.with_overrides(salt; xRadi=zeros(14)))
            @test iszero(frequency(contributions(recipe, sc)))
        end
        for sc in (Het.with_overrides(salt; xArea=areas(SSA=-1e-5)),
                   Het.with_overrides(salt; xRadi=zeros(13)),
                   Het.with_overrides(liquid; RELHUM=NaN))
            @test_throws ArgumentError contributions(recipe, sc)
        end
    end

    # fullchem_RateLawFuncs.F90, NO2uptk1stOrdAndCloud at RH 55%.
    gammas = (fill(1e-8, 7)..., 5e-6, 1e-4, 1e-6, 5.0005e-5, 5.0005e-5, 1e-4, 1e-4)
    all_bins = Het.with_overrides(liquid; T=260.0, NUMDEN=1.25e19, stratBox=true,
        xArea=1e-6 .* (1:14), xRadi=2e-5 .* (1:14), aIce=1e-3)
    @testset "all aerosol bins and mixed cloud" begin
        parts = contributions(recipe, all_bins)
        @test isequal(parts, contributions(retained, all_bins))
        @test length(parts.surfaces) == length(BINS)
        for (i, p) in enumerate(parts.surfaces)
            @test (p.id, p.term_id) == (BINS[i], TERMS[i])
            @test p.gamma ≈ gammas[i] rtol=1e-12
            @test p.area ≈ 100 * all_bins.xArea[i] rtol=1e-12
            k = aerosol_k(all_bins, all_bins.xArea[i], all_bins.xRadi[i], gammas[i])
            @test p.area * p.velocity ≈ k rtol=1e-12
        end
        @test parts.cloud ≈ cloud_k(all_bins) rtol=1e-10
        @test frequency(parts) ≈ legacy(all_bins) rtol=1e-10
    end

    # Keep the original non-contiguous species IDs and the real row. Water
    # belongs to the box but this reaction draws its water from outside it.
    species = filter(s -> s.name in ("NO2", "HNO3", "HNO2", "H2O"), full.species)
    r = recipe
    law = GI.Channel(r.mechanism, r.variant, r.source, r.channel, 1, r.comment_line, r.batch,
                     r.rate_function, r.equation, r.order, r.bath, r.state_educt, r.law)
    rx = ReactionData(; reactants=row.reactants, products=row.products, kinetics=law)
    mech = Mechanism(; species, reactions=[rx])
    run = GI._lower(mech, [law]; checks=true, volume=0.002)
    (; box, model) = run
    @testset "Held coefficients follow the grid and live NO₂ follows the solver" begin
        C = 1e-3
        u0 = initial_state(model, Dict("NO2"=>C, "HNO3"=>0.0, "HNO2"=>0.0, "H2O"=>1e-3))
        time = Float64[]
        wet = Het.with_overrides(CLEAR; RELHUM=70.0, xArea=areas(SSA=0.05))
        function pulse(t)
            push!(time, t)
            return 0.3 <= t < 0.8 ? wet : CLEAR
        end
        temperature = CLEAR.T
        layer = GI.refresh_layer(run; scenario=pulse, dt=0.1, temperature)
        jtable = (; ptimes=[0.0], pvals=[Float64[]], pchans=String[], pcol=Dict())
        sol = BoxCore.solve_run(box; u0, days=1/86400, temperature, solver_name="tsit5",
                                mode="frozen", j_scale=1.0, jtable, het_layer=layer)
        @test time == collect(0.0:0.1:1.0)
        k = aerosol_k(wet, 0.05, 1e-5, 1e-4)
        final(s) = sol.u[end, findfirst(==(s), sol.names)]
        @test sol.t[end] == 1.0
        @test final("NO2") / C ≈ exp(-0.5 * k) rtol=1e-6
        @test final("HNO2") ≈ (C - final("NO2")) / 2 rtol=1e-8
        @test_throws ArgumentError GI.refresh_layer(run; scenario=CLEAR, temperature=310.0).init(u0)
        wrong = GI.snapshot([retained], wet, Dict{String,Float64}())
        @test_throws ArgumentError GI.source_diagnostics(run, sol.u[end,:], 1.0,
            wrong; source_id=:R784_c1, temperature)
        for alter! in (reverse!, pop!)
            rates = GI.snapshot([law], wet, Dict{String,Float64}())
            alter!(only(rates).parts)
            @test_throws ArgumentError GI.source_diagnostics(run, sol.u[end,:], 1.0,
                rates; source_id=:R784_c1, temperature)
        end
    end
    @testset "Overlapping 2 L solves keep their own initials and held rates" begin
        wet = Het.with_overrides(CLEAR; RELHUM=70.0, xArea=areas(SSA=0.05))
        k = aerosol_k(wet, 0.05, 1e-5, 1e-4)
        function exposure(c, start, next)
            u0 = Dict("NO2"=>c, "HNO3"=>0.0, "HNO2"=>0.0, "H2O"=>1e-3)
            scenario(t) = iszero(t) ? start : next
            layer = GI.refresh_layer(run; scenario, dt=1.0, temperature=CLEAR.T)
            seen = Ref{Float64}()
            function observe!(integ)
                if integ.t == 1.0
                    seen[] = integ.ps[Initial(box.byname["NO2"])]
                end
                layer.cb.affect!(integ)
                yield()
            end
            cb = DiscreteCallback(layer.cb.condition, observe!; save_positions=(false, false))
            jtable = (; ptimes=[0.0], pvals=[Float64[]], pchans=String[], pcol=Dict())
            sol = BoxCore.solve_run(box; u0, days=2/86400, temperature=CLEAR.T,
                solver_name="tsit5", mode="frozen", j_scale=1.0, jtable,
                het_layer=(; layer..., cb), saveat=1.0, reltol=1e-9)
            return seen[], sol.u[:, box.gas.index["NO2"]]
        end
        a = @async exposure(1e-3, CLEAR, wet)
        b = @async exposure(1e-3, CLEAR, CLEAR)
        first_run, second_run = fetch(a), fetch(b)
        @test first_run[1] == 1e-3 * box.gas.scale
        @test second_run[1] == 1e-3 * box.gas.scale
        @test first_run[2] ≈ 1e-3 .* [1, 1, exp(-k)] rtol=1e-6
        @test second_run[2] ≈ fill(1e-3, 3)
        @test first(exposure(2e-3, CLEAR, CLEAR)) == 2e-3 * box.gas.scale
        @test last(exposure(1e-3, wet, CLEAR)) ≈ 1e-3 .* [1, exp(-k), exp(-k)] rtol=1e-6
        @test exposure(1e-3, CLEAR, wet) == first_run
    end
    @testset "Only the declared irreversible first-order row can be replaced" begin
        @test_throws ArgumentError GI._assemble(mech, [law, law])
        second_order = ReactionMeta(orders=Dict(only(keys(row.reactants))=>2.0))
        for override in ((; meta=second_order), (; reverse_policy=ThermoReverse()))
            drift = ReactionData(; reactants=row.reactants, products=row.products,
                                 kinetics=law, override...)
            wrong = Mechanism(; species, reactions=[drift])
            @test_throws ArgumentError GI._assemble(wrong, [law])
        end
        mktempdir() do dir
            path = joinpath(dir, basename(STANDARD))
            write(path, replace(read(STANDARD, String),
                  "NO2 => 0.5 HNO3 + 0.5 HNO2" => "NO2 => HNO3 + HNO2"))
            @test_throws ArgumentError GI.inventory(path)
            @test_throws ArgumentError GI.default_backend(path)
            write(path, read(BoxCore.find_mech_yaml("geoschem_fullchem_het_1480_unstripped")))
            @test_throws ArgumentError GI.default_backend(path)
        end
    end
    mixed = Het.with_overrides(liquid; xArea=areas(DU1=2e-5, DU7=3e-5, SSA=1e-5),
                              xRadi=1e-5 .* (1:14))
    @testset "single-row RHS and diagnostics, $name" for (name, sc) in
            (("off", CLEAR), ("SSA", salt), ("cloud", liquid),
             ("two dust bins, SSA and cloud", mixed), ("all bins", all_bins))
        expected = Dict(id => aerosol_k(sc, sc.xArea[i], sc.xRadi[i], gammas[i])
                        for (i, id) in enumerate(BINS))
        expected[:cloud] = cloud_k(sc)
        k = sum(values(expected))
        @test k ≈ legacy(sc) rtol=1e-10

        @test model.replaced == Dict(1=>:R784_c1)
        no2, hno3, hno2 = (Gas(model.air, id) for id in (:NO2, :HNO3, :HNO2))
        ig, ia, ib, iw = (box.gas.index[s]
                         for s in ("NO2", "HNO3", "HNO2", "H2O"))
        C = 1e-8
        u0 = initial_state(model, Dict("NO2"=>C, "HNO3"=>0.0, "HNO2"=>0.0, "H2O"=>1e-3))
        layer = GI.refresh_layer(run; scenario=sc, temperature=sc.T)
        params = Dict{Any,Float64}(BoxCore.initial_pairs(box, u0))
        merge!(params, Dict(layer.init(u0)))
        prob = ODEProblem(box.sys, params, (0.0, 3600.0))
        @test length(prob.u0) == 4
        du = similar(prob.u0)
        prob.f(du, prob.u0, prob.p, 0.0)
        du = box.gas(du)
        @test -du[ig] ≈ k * C rtol=1e-10
        @test du[ia] ≈ k * C / 2 rtol=1e-10
        @test du[ib] ≈ k * C / 2 rtol=1e-10
        @test du[ia] + du[ib] ≈ -du[ig] rtol=1e-12
        @test iszero(du[iw])

        rates = GI.snapshot([law], sc, Dict{String,Float64}())
        d = GI.source_diagnostics(run, [u0[n] for n in box.gas.names], 0.0, rates; source_id=:R784_c1, temperature=sc.T)
        @test d.net ≈ k * C rtol=1e-10
        @test d.external[:H2O] ≈ -k * C / 2 rtol=1e-10
        @test d.νR[no2] ≈ du[ig] rtol=1e-12
        @test d.νR[hno3] ≈ du[ia] rtol=1e-12
        @test d.νR[hno2] ≈ du[ib] rtol=1e-12
        @test allunique(s.instance_id for s in d.steps)
        @test Set(s.instance_id for s in d.steps) == keys(expected)
        for step in d.steps
            @test (step.source_id, step.gas_id) == (:R784_c1, :NO2)
            @test step.k ≈ expected[step.instance_id] rtol=1e-10
            @test step.R ≈ expected[step.instance_id] * C rtol=1e-10
            @test step.νR[no2] == -step.R
            @test step.νR[hno3] == step.νR[hno2] == step.R / 2
            if step.instance_id == :cloud
                @test ismissing(step.j)
            else
                @test step.a * step.j ≈ step.R rtol=1e-12
            end
        end

        empty_gas = copy(prob.u0)
        empty_gas[ig] = 0.0
        prob.f(du, empty_gas, prob.p, 1.0)
        @test all(iszero, du)

        if sc === mixed
            sol = solve(prob, Tsit5(); abstol=BoxCore.raw_state(box.gas, 1e-20), reltol=1e-10, saveat=600.0)
            @test sol.retcode == ReturnCode.Success
            for (u, t) in zip(sol.u, sol.t)
                @test box.gas(u, ig) / C ≈ exp(-k * t) rtol=1e-6
                @test sum(box.gas(u, i) for i in (ig, ia, ib)) ≈ C rtol=1e-8
                @test u[iw] == prob.u0[iw]
            end
        end
    end
end

"--fortran" in ARGS && include("r784_fortran.jl")

end
